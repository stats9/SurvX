# Causal forests (Athey, Tibshirani and Wager 2019; Wager and Athey 2018) and causal survival forests (Cui et al. 2023).
# The nuisance regressions are forests of this package, the scores and the effects are computed by the core
# (sc_rf_*); this file arranges the data.

SurvXCausalForest <- S7::new_class("SurvXCausalForest", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any, forest = SurvXForest, treatment = S7::class_character, levels = S7::class_character,
    W = S7::class_numeric, e = S7::class_numeric, m = S7::class_numeric,
    num = S7::class_numeric, den = S7::class_numeric,        # parts of the doubly robust score
    tau = S7::class_numeric, variance = S7::class_numeric,   # out-of-bag effects and their variance
    survival = S7::class_any,                                # NULL, or list(horizon, target)
    outcome = S7::class_character, cluster = S7::class_any
  ))

#' Causal forests: effects of a treatment that differ between subjects
#'
#' @description
#' Estimates the effect of a two-valued treatment given the covariates, \eqn{\tau(x)}, with a causal forest (Athey,
#' Tibshirani and Wager 2019). With a numeric or 0/1 response the effect is a difference of means; with
#' \code{Event(time, status)} a causal survival forest (Cui et al. 2023) estimates the difference of the restricted mean
#' survival time, or of the survival probability, at \code{horizon}. Outcome and treatment are first regressed on the
#' covariates (out of bag), which makes the estimate insensitive to small errors of these regressions.
#'
#' \strong{Use it when} you ask for whom a treatment works. The causal reading needs that the covariates hold every
#' confounder, that every subject could have received either treatment, and no interference between subjects.
#' For one average effect with a model of your choice see \code{\link{adjusted_risk}}.
#'
#' \strong{Use something else when} you want predictions and not effects (\code{\link{rforest}}), an average effect from
#' regression models or weighting (\code{\link{adjusted_risk}}), or separable effects with competing events
#' (\code{\link{separable_effects}}).
#' @param formula response \code{~} covariates (not the treatment).
#' @param data a data frame.
#' @param treatment name of the treatment column: 0/1, logical, or two levels (the first is the control).
#' @param horizon,target for \code{Event()} responses: the time, and \code{"rmst"} (restricted mean survival time) or
#'   \code{"survival"} (probability of surviving beyond it).
#' @param ntree,nuisance_trees number of trees of the causal forest and of the preliminary regressions.
#' @param mtry,nodesize,sample_fraction,honesty,bags as in \code{\link{rforest}}; the little bags give the variance.
#'   In the causal forest each daughter of a split keeps at least \code{nodesize} rows of each treatment group (Wager
#'   and Athey 2018); \code{honesty} refers to this forest, the preliminary regressions are always honest.
#' @param propensity optional known probabilities of treatment (randomised trial), above 0 and below 1: one number, or one
#'   for each row.
#' @param cluster cluster of every row.
#' @param threads,seed,rng as in \code{\link{rforest}}.
#' @details
#' The outcome \eqn{Y} and the treatment \eqn{W} are first predicted from the covariates alone, \eqn{m(x)} and \eqn{e(x)};
#' the forest is then grown on the residuals, each split chosen to separate subjects with different effects (Athey et al.
#' 2019, sec. 6), and \eqn{\tau(x)} solves the residual-on-residual regression with the neighbourhood weights of the forest.
#' For censored times the doubly robust score of Cui et al. (2023) is used, with survival and censoring forests.
#'
#' @section Interpreting the result:
#' An effect of 2 means that the outcome of a subject with these covariates is higher by 2 units with the second level of
#' the treatment than with the first; with \code{target = "rmst"} a number of time units lived event-free before
#' \code{horizon}; with \code{target = "survival"} a difference of probabilities (0.05 is 5 percentage points). A positive
#' number is good or bad according to the meaning of the outcome. The effect of one subject is never observed: the numbers
#' are averages over similar subjects, their limits are wide, and a ranking of subjects should be checked in groups,
#' \code{plot(fit, "groups")}.
#'
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{No unmeasured confounding}{cannot be checked from the data; it rests on the design and the choice of covariates.}
#'   \item{Overlap}{every subject could have had either treatment: \code{plot(fit, "overlap")} shows the estimated
#'     probabilities, which must stay away from 0 and 1.}
#'   \item{No interference and one version of each treatment}{a matter of the design.}
#'   \item{Independent censoring given covariates and treatment}{for \code{Event()} responses; and every subject has a
#'     positive probability of being uncensored at \code{horizon}.}
#' }
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{the treatment must have exactly two values}}{compare two groups at a time.}
#'   \item{\dQuote{the treatment must not be among the covariates}}{remove it from the formula.}
#'   \item{\dQuote{estimated probabilities of treatment equal to 0 or 1: the arms do not overlap; ...}}{restrict the data to
#'     subjects who could receive either treatment, or give \code{propensity} for a randomised trial.}
#'   \item{\dQuote{horizon is beyond the follow-up}, \dQuote{no event before the horizon}}{choose a horizon inside the
#'     observed times.}
#'   \item{\dQuote{causal_forest() takes one event type; ...}}{for competing risks use
#'     \code{adjusted_risk(method = "aiptw")}.}
#'   \item{\dQuote{propensity must be probabilities between 0 and 1: ...}}{give one number or one for each row.}
#' }
#'
#' @section Works with:
#' \code{predict()}, \code{\link{average_effect}}, \code{\link{importance}} (split statistics), \code{plot()},
#' \code{ggplot2::autoplot()}, \code{summary()}, \code{as.data.frame()}, \code{update()}, \code{nobs()}, \code{formula()},
#' \code{model.matrix()}. Refused with a message: \code{coef()}, \code{vcov()}, \code{confint()}, \code{logLik()},
#' \code{residuals()}, \code{simulate()}; the evaluators of predicted risks do not apply to effects.
#'
#' @section Validation:
#' Against \code{grf} 2.6.1 on 10 simulated data sets with known effects (n = 2000): mean squared error of the effects 0.0267
#' in both packages for a continuous outcome and 0.0021 for survival, coverage of the 95 percent intervals 0.90 to 0.91 here
#' and 0.89 to 0.90 there, average effects equal within their standard errors (register of oracles, section 111).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXCausalForest} with \code{predict()}, \code{\link{average_effect}},
#'   \code{\link{importance}} and \code{plot()}.
#' @references
#' Athey S, Tibshirani J, Wager S (2019). Generalized random forests. Annals of Statistics 47:1148-1178.
#'
#' Athey S, Wager S (2019). Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51.
#'
#' Breiman L (2001). Random forests. Machine Learning 45:5-32.
#'
#' Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating heterogeneous treatment effects with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211.
#'
#' Wager S, Athey S (2018). Estimation and inference of heterogeneous treatment effects using random forests. Journal of the American Statistical Association 113:1228-1242.
#'
#' All references: \code{sx_references("causal_forest")}.
#' @seealso \code{\link{average_effect}}, \code{\link{rforest}}, \code{\link{adjusted_risk}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = runif(500), x2 = runif(500), a = rbinom(500, 1, 0.5))
#' d$y <- d$x2 + 2 * d$a * d$x1 + rnorm(500)
#' f <- causal_forest(y ~ x1 + x2, d, "a", ntree = 500, seed = 1, rng = "core")
#' f
#' head(predict(f, se.fit = TRUE)$fit)
#' plot(f)
#' @export
causal_forest <- function(formula, data, treatment, horizon = NULL, target = c("rmst", "survival"), ntree = 2000L,
                          mtry = NULL, nodesize = 5L, sample_fraction = 0.5, honesty = TRUE, bags = 20L, propensity = NULL,
                          cluster = NULL, nuisance_trees = 500L, threads = 1L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); target <- match.arg(target); rng <- match.arg(rng)
  seed <- .resolve_seed(seed, rng)
  if (missing(data) || !is.data.frame(data)) stop("data must be a data frame", call. = FALSE)
  if (missing(treatment) || !is.character(treatment) || length(treatment) != 1L || !treatment %in% names(data))
    stop("treatment: the name of a column of data, for example treatment = \"arm\"", call. = FALSE)
  d <- .rf_data(formula, data[setdiff(names(data), treatment)])
  if (identical(formula[[length(formula)]], quote(.))) formula <- .sx_undot(formula, data[setdiff(names(data), treatment)])
  cl$formula <- formula   # the formula itself, also when it was given as a variable: formula() and assess() read it from the call
  if (treatment %in% all.vars(formula[[length(formula)]]) && !identical(formula[[length(formula)]], quote(.)))
    stop("the treatment must not be among the covariates", call. = FALSE)
  if (d$unsupervised || d$multi) stop("causal_forest() needs one response: a number or Event(time, status)", call. = FALSE)
  a <- data[[treatment]]
  if (is.logical(a)) a <- as.integer(a)
  lv <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(as.character(a[!is.na(a)])))
  if (length(lv) != 2L) stop("the treatment must have exactly two values", call. = FALSE)
  W <- as.double(as.character(a) == lv[2L]); W[is.na(a)] <- NA_real_
  y <- d$y
  surv <- inherits(y, "SurvXEvent")
  enc <- .rf_encode(d$mf, d$labels)
  X <- enc$X
  if (anyNA(X)) stop("missing values in ", paste(colnames(X)[colSums(is.na(X)) > 0L], collapse = ", "), "; remove those rows", call. = FALSE)
  if (anyNA(W)) stop("the treatment has missing values", call. = FALSE)
  if (surv) {
    yy <- unclass(y)
    if (anyNA(yy)) stop("the response has missing values", call. = FALSE)
    if (ncol(yy) > 2L) stop("causal_forest() does not support delayed entry: the doubly robust score of Cui et al. (2023) is for right censoring", call. = FALSE)
    time <- as.double(yy[, 1L]); status <- as.integer(round(yy[, 2L]))
    if (max(status) > 1L) stop("causal_forest() takes one event type; for competing risks see adjusted_risk(method = \"aiptw\") with csc() or fg()", call. = FALSE)
    if (is.null(horizon) || !is.numeric(horizon) || length(horizon) != 1L || !(horizon > 0))
      stop("horizon: the time up to which the effect is measured", call. = FALSE)
    if (!any(status == 1L & time <= horizon)) stop("no event before the horizon", call. = FALSE)
    if (.sx_cmp("gt", horizon, .sx_reduce("max", time))) stop("horizon is beyond the follow-up", call. = FALSE)
    Y <- time
  } else {
    if (is.factor(y) && nlevels(y) == 2L) y <- as.integer(y) - 1L
    if (is.logical(y)) y <- as.integer(y)
    if (!is.numeric(y) || anyNA(y) || any(!is.finite(y))) stop("the response must be numeric or 0/1 without missing values", call. = FALSE)
    if (!is.null(horizon)) stop("horizon is for Event() responses", call. = FALSE)
    Y <- as.double(y)
  }
  n <- nrow(X); p <- ncol(X)
  if (n < 50L) stop("a causal forest needs at least 50 rows", call. = FALSE)
  cluster_code <- .rf_codes(cluster, n, "cluster")
  ntree <- .rf_count(ntree, "ntree", 50L); bags <- .rf_count(bags, "bags")
  if (ntree %% bags != 0L) stop("ntree must be a multiple of bags", call. = FALSE)
  nuisance_trees <- .rf_count(nuisance_trees, "nuisance_trees", 50L)
  mtry <- mtry %||% .sx_ew("pmin", .sx_ew("ceiling", .sx_ew("add", .sx_ew("sqrt", p), 20)), p)
  mtry <- .rf_count(mtry, "mtry")
  if (mtry > p) stop("mtry cannot exceed the number of covariates (", p, ")", call. = FALSE)
  base <- list(ntree = nuisance_trees, mtry = mtry, nodesize = 5L, minevent = 0L, nodedepth = -1L, nsplit = 0L, splitmethod = "axis",
               oblique = 0L, sample = "subsample", sample_fraction = 0.5, honesty = TRUE, honesty_fraction = 0.5, bags = 1L,
               alpha = 0.05, minprop = 0.1, threads = .rf_count(threads, "threads"), seed = seed, rng = rng, variance = "infjack",
               na_action = "refuse", probs = NULL)
  # a forest of this file: regression, or survival when `surv_y`
  make <- function(Xm, xtype, Ym, family, rule, s, fam_code, stream, moment = 0L) {
    o <- .rf_options(s, 1L, moment = moment)
    sd_k <- .seed_plus(seed, stream)
    g <- .rf_grow(fam_code, .rf_rules[[rule]], Xm, xtype, Ym, integer(ncol(Ym)), s$ntree, o$ip, o$dp, NULL, cluster_code, NULL, NULL,
                  s$threads, sd_k)
    leaf <- .rf_apply(g$trees, s$ntree, Xm, xtype, s$threads)
    SurvXForest(model_call = cl, terms = d$terms, family = family, splitrule = rule, X = Xm, xtype = xtype, xlevels = enc$xlevels,
                Y = Ym, ytype = integer(ncol(Ym)), ylevels = NULL, ynames = d$ynames, time = NULL, status = NULL, weights = NULL,
                cluster = cluster_code, id = NULL, n = as.integer(nrow(Xm)), ncause = 1L, trees = g$trees, ntree = as.integer(s$ntree),
                inbag = g$inbag, leaf = leaf, grid = numeric(0), utimes = numeric(0), ucount = numeric(0), settings = s, oob = NULL,
                error = NULL, extra = list())
  }
  regress <- function(v, stream) {
    f <- make(X, enc$xtype, matrix(v), "regression", "variance", base, .rf_family_codes[["regression"]], stream)
    .rf_average(f, .rf_values(f, 6L), f@leaf, n, oob = TRUE)$out[, 1L]
  }
  if (!is.null(propensity)) {
    if (!is.numeric(propensity) || !length(propensity) %in% c(1L, n) || anyNA(propensity) || any(propensity <= 0 | propensity >= 1))
      stop("propensity must be probabilities between 0 and 1: one number, or one for each of the ", n, " rows", call. = FALSE)
    e <- as.double(rep_len(propensity, n))
  } else e <- regress(W, 1L)
  if (anyNA(e)) stop("some rows are never out of bag; increase nuisance_trees", call. = FALSE)
  if (any(e <= 0 | e >= 1))
    stop("estimated probabilities of treatment equal to 0 or 1: the arms do not overlap; restrict the data or give propensity", call. = FALSE)
  w_res <- .sx_ew("sub", W, e)
  if (!surv) {
    m <- regress(Y, 2L)
    y_res <- .sx_ew("sub", Y, m)
    num <- .sx_ew("mul", w_res, y_res); den <- .sx_ew("mul", w_res, w_res)
    fit_Y <- cbind(y_res, w_res, W); moment <- 1L
  } else {
    # survival and censoring forests of (covariates, treatment) on the grid of observed times up to the horizon
    grid <- c(0, sort(unique(time[time <= horizon])))
    if (length(grid) > 201L) grid <- unique(c(0, .sx_quantile(grid[-1L], .sx_ew("div", seq_len(200L), 200), type = 1L)))
    XW <- cbind(X, .treatment = W); xt <- c(enc$xtype, 0L)
    s_surv <- base; s_surv$nodesize <- 15L; s_surv$nsplit <- 10L; s_surv$mtry <- min(ncol(XW), s_surv$mtry)
    surv_forest <- function(event, stream) make(XW, xt, cbind(time = time, status = event), "survival", "logrank", s_surv,
                                                .rf_family_codes[["survival"]], stream)
    fS <- surv_forest(status, 3L)
    vS <- .rf_values(fS, 1L, grid = grid)
    S_at <- function(leaf) .rf_average(fS, vS, leaf, n, oob = TRUE)$out
    K <- length(grid)
    Q_of <- function(S) {
      r <- .rf_C("SX_rf_survival_q", n, K, 1L, grid, .rm(S), as.double(horizon), match(target, c("rmst", "survival")) - 1L, Q = double(as.double(n) * K))
      matrix(r$Q, n, K, byrow = TRUE)
    }
    arm <- function(w) { Xw <- XW; Xw[, ncol(Xw)] <- w; S_at(.rf_apply(fS@trees, fS@ntree, Xw, xt, threads)) }
    q1 <- Q_of(arm(1))[, 1L]; q0 <- Q_of(arm(0))[, 1L]
    m <- .sx_ew("add", .sx_ew("mul", e, q1), .sx_ew("mul", .sx_ew("complement", e), q0))
    Q <- Q_of(S_at(fS@leaf))
    censored <- .sx_ew("sub", 1, status)
    SC <- if (any(status == 0L & time <= horizon)) {
      fC <- surv_forest(as.integer(censored), 4L)
      .rf_average(fC, .rf_values(fC, 1L, grid = grid), fC@leaf, n, oob = TRUE)$out
    } else matrix(1, n, K)
    k <- K - 1L
    r <- .C("SX_rf_causal_survival", n, k, 1L, grid[-1L], .rm(SC[, -1L, drop = FALSE]), .rm(Q[, -1L, drop = FALSE]), Q[, 1L], W, e, m,
            time, status, as.double(horizon), match(target, c("rmst", "survival")) - 1L, num = double(n), den = double(n), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    if (r$rc == -2L)
      stop("the estimated probability of remaining uncensored is 0 before the horizon; choose an earlier horizon", call. = FALSE)
    .sx_rc(r$rc, "causal survival scores")
    num <- r$num; den <- r$den
    fit_Y <- cbind(num, den, W); moment <- 3L
  }
  s <- base
  s$ntree <- ntree; s$nodesize <- .rf_count(nodesize, "nodesize"); s$sample_fraction <- .rf_share(sample_fraction, "sample_fraction")
  s$honesty <- isTRUE(honesty); s$bags <- bags; s$variance <- if (bags > 1L) "littlebags" else "infjack"
  f <- make(X, enc$xtype, fit_Y, "regression", "variance", s, .rf_family_codes[["moment"]], 5L, moment = moment)
  r <- .rf_weighted(f, if (surv) 4L else 2L, f@leaf, n, oob = TRUE, tree = TRUE)
  tree <- r$tree; tree[is.na(tree)] <- NaN
  SurvXCausalForest(model_call = cl, settings = .sx_settings(), forest = f, treatment = treatment, levels = lv, W = W, e = e, m = m, num = num, den = den,
                    tau = r$out[, 1L], variance = .rf_variance(f, tree, n),
                    survival = if (surv) list(horizon = as.double(horizon), target = target),
                    outcome = d$ynames[1L], cluster = cluster_code)
}

.rf_effect_word <- function(x) {
  what <- if (is.null(x@survival)) paste0("mean ", x@outcome)
          else if (x@survival$target == "rmst") paste0("restricted mean survival time to ", format(x@survival$horizon))
          else paste0("probability of surviving beyond ", format(x@survival$horizon))
  paste0(what, ", ", x@treatment, " = ", x@levels[2L], " minus ", x@levels[1L])
}

#' Average treatment effect of a causal forest
#'
#' @description
#' The augmented inverse probability weighted (doubly robust) average of the effects, with a standard error that
#' respects clusters (Athey and Wager 2019).
#'
#' \strong{Use it when} you want one number for the population or for a subgroup chosen before looking at the effects.
#'
#' \strong{Use something else when} you want effects for single subjects (\code{predict()} of a
#' \code{\link{causal_forest}}) or an average effect from regression models (\code{\link{adjusted_risk}}).
#' @param object a \code{\link{causal_forest}}.
#' @param subset logical vector or row numbers of a subgroup; default every row.
#' @param level level of the interval.
#' @param ... not used.
#' @details
#' Each row gives a score: its estimated effect plus a correction by its residual, weighted by the inverse of the estimated
#' probability of the treatment it received. The estimate is the mean of the scores and its standard error their standard
#' deviation over the square root of their number; with \code{cluster} the scores are first summed within clusters (Athey
#' and Wager 2019). The estimate stays consistent when the forest of effects is biased, provided the two preliminary
#' regressions are good enough.
#'
#' @section Interpreting the result:
#' \code{estimate = 1.2, se = 0.3, lower = 0.6, upper = 1.8} means: on average over the rows used, the second treatment
#' raises the outcome (or the restricted mean survival time, or the survival probability) by 1.2 units, and values from 0.6
#' to 1.8 are compatible with the data. A subgroup chosen after looking at the estimated effects gives limits that are too
#' narrow.
#'
#' @section Assumptions and how to check them:
#' Those of \code{\link{causal_forest}}: no unmeasured confounding, overlap (\code{plot(fit, "overlap")}), no interference,
#' and for censored times independent censoring. Probabilities of treatment near 0 or 1 make the estimate unstable.
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{subset must be a logical vector with one value per row, or row numbers}}{give the subgroup in one of these
#'     two forms.}
#'   \item{\dQuote{subset holds fewer than two rows}}{a standard error needs at least two.}
#' }
#'
#' @section Works with:
#' The result is an ordinary data frame and can be printed, bound and plotted as such.
#'
#' @section Validation:
#' Against \code{grf::average_treatment_effect} on 10 simulated data sets (n = 2000): errors and standard errors agree
#' (continuous outcome 0.0495 and 0.0494; survival 0.0157 and 0.0156; register of oracles, section 111).
#' @return A data frame with \code{estimate}, \code{se}, \code{lower}, \code{upper} and \code{n}.
#' @references
#' Athey S, Wager S (2019). Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51.
#'
#' Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating heterogeneous treatment effects with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211.
#'
#' All references: \code{sx_references("average_effect")}.
#' @seealso \code{\link{causal_forest}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = runif(500), x2 = runif(500), a = rbinom(500, 1, 0.5))
#' d$y <- d$x2 + 2 * d$a * d$x1 + rnorm(500)
#' f <- causal_forest(y ~ x1 + x2, d, "a", ntree = 500, seed = 1, rng = "core")
#' average_effect(f)
#' average_effect(f, subset = d$x1 > 0.5)
#' @export
average_effect <- S7::new_generic("average_effect", "object", function(object, ..., subset = NULL, level = 0.95) { .sx_check_args(); S7::S7_dispatch() })
S7::method(average_effect, SurvXCausalForest) <- function(object, ..., subset = NULL, level = 0.95) {
  .sx_check_args()
  x <- object; n <- length(x@tau)
  keep <- rep(1L, n)
  if (!is.null(subset)) {
    if (is.logical(subset) && length(subset) == n && !anyNA(subset)) keep <- as.integer(subset)
    else if (is.numeric(subset) && all(subset %in% seq_len(n))) keep <- as.integer(seq_len(n) %in% subset)
    else stop("subset must be a logical vector with one value per row, or row numbers", call. = FALSE)
    if (sum(keep) < 2L) stop("subset holds fewer than two rows", call. = FALSE)
  }
  oc <- .rf_opt(x@cluster)
  tau <- x@tau; tau[is.na(tau)] <- 0
  keep[is.na(x@tau)] <- 0L
  r <- .rf_C("SX_rf_average_effect", n, tau, x@num, x@den, x@e, oc[[1L]], oc[[2L]], 1L, keep, est = double(1), se = double(1),
             0L, double(1), .what = "average effect")
  lim <- .rf_limits(r$est, .sx_ew("mul", r$se, r$se), level)
  data.frame(estimate = r$est, se = r$se, lower = lim$lower, upper = lim$upper, n = sum(keep))
}

S7::method(predict, SurvXCausalForest) <- function(object, newdata = NULL, se.fit = FALSE, level = 0.95, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a causal forest", NULL)
  x <- object; f <- x@forest
  if (is.null(newdata)) { fit <- x@tau; v <- x@variance }
  else {
    X <- .rf_newX(f, newdata); m <- nrow(X)
    if (anyNA(X)) stop("newdata has missing covariate values", call. = FALSE)
    leaf <- .rf_apply(f@trees, f@ntree, X, f@xtype, f@settings$threads)
    r <- .rf_weighted(f, if (is.null(x@survival)) 2L else 4L, leaf, m, tree = se.fit)
    fit <- r$out[, 1L]
    if (se.fit) { tree <- r$tree; tree[is.na(tree)] <- NaN; v <- .rf_variance(f, tree, m) }
  }
  if (!se.fit) return(fit)
  c(list(fit = fit), .rf_limits(fit, v, level))
}

S7::method(print, SurvXCausalForest) <- function(x, ...) {
  a <- average_effect(x)
  cat(if (is.null(x@survival)) "Causal forest" else "Causal survival forest", "\n\n", sep = "")
  cat("Effect: ", .rf_effect_word(x), "\n", sep = "")
  cat("Rows: ", length(x@tau), " (", sum(x@W == 0), " ", x@levels[1L], ", ", sum(x@W == 1), " ", x@levels[2L], "), trees: ", x@forest@ntree, "\n\n", sep = "")
  cat("Average effect: ", .num(a$estimate, 4L), " (se ", .num(a$se, 4L), ", 95% interval ", .num(a$lower, 4L), " to ", .num(a$upper, 4L), ")\n", sep = "")
  q <- .sx_quantile(x@tau, c(0.1, 0.5, 0.9))
  cat("Out-of-bag effects of the rows: 10% ", .num(q[1L], 4L), ", median ", .num(q[2L], 4L), ", 90% ", .num(q[3L], 4L), "\n", sep = "")
  cat("See plot(x, \"groups\") before reading differences between rows as real.\n")
  cat("\nMethods: Athey, Tibshirani & Wager (2019)", if (!is.null(x@survival)) "; Cui et al. (2023)", ". See sx_references().\n", sep = "")
  invisible(x)
}
S7::method(summary, SurvXCausalForest) <- function(object, ...) {
  print(object)
  cat("\nSplit importance:\n")
  i <- importance(object)
  o <- utils::head(order(i$importance, decreasing = TRUE), 10L)
  print(data.frame(variable = i$variable[o], importance = .num(i$importance[o], 4L)), row.names = FALSE)
  invisible(object)
}
S7::method(as.data.frame, SurvXCausalForest) <- function(x, row.names = NULL, optional = FALSE, ...) {
  l <- predict(x, se.fit = TRUE)
  data.frame(effect = l$fit, se = l$se, lower = l$lower, upper = l$upper, propensity = x@e, treatment = x@levels[x@W + 1])
}
S7::method(nobs, SurvXCausalForest) <- function(object, ...) length(object@tau)
S7::method(formula, SurvXCausalForest) <- function(x, ...) stats::formula(x@model_call$formula)
S7::method(coef, SurvXCausalForest) <- .rf_no("coef", "it has no parameters; see average_effect() and predict()")
S7::method(vcov, SurvXCausalForest) <- .rf_no("vcov", "it has no parameters; predict(se.fit = TRUE) gives standard errors")
S7::method(confint, SurvXCausalForest) <- .rf_no("confint", "use average_effect() or predict(se.fit = TRUE)")
S7::method(logLik, SurvXCausalForest) <- .rf_no("logLik", "it has no likelihood")
S7::method(residuals, SurvXCausalForest) <- .rf_no("residuals", "the effect of a single row is not observed")
S7::method(model.matrix, SurvXCausalForest) <- function(object, ...) object@forest@X
S7::method(update, SurvXCausalForest) <- function(object, ..., evaluate = TRUE) {
  cl <- object@model_call
  extra <- match.call(expand.dots = FALSE)$...
  for (a in names(extra)) cl[[a]] <- extra[[a]]
  if (evaluate) eval(cl, parent.frame()) else cl
}
S7::method(simulate, SurvXCausalForest) <- .sx_no_simulate("a causal forest", "it does not specify a distribution to draw from; use sim_surv() for simulated data")

S7::method(importance, SurvXCausalForest) <- function(object, ..., type = c("permute", "random", "anti", "conditional", "split", "holdout"),
                                                      se = c("none", "delete_d", "subsample", "bootstrap"), B = 100L, groups = NULL,
                                                      measure = c("default", "brier", "gmean"), condition = NULL,
                                                      ensemble = TRUE, level = 0.95, seed = NULL) {
  .sx_check_args()
  # the defaults of the generic (vectors of choices) mean the only choice of a causal forest
  if (length(type) == 1L && type != "split")
    stop("a causal forest has no observed effect to compare with, so only the split importance (type = \"split\") is defined", call. = FALSE)
  if (length(se) == 1L && se != "none") stop("standard errors are not available for the split importance", call. = FALSE)
  unused <- c(groups = !is.null(groups), condition = !is.null(condition), measure = length(measure) == 1L && measure != "default")
  if (any(unused)) stop(names(which(unused))[1L], " is not used with the split importance of a causal forest", call. = FALSE)
  f <- object@forest; names_x <- colnames(f@X); p <- length(names_x)
  v <- .rf_values(f, 6L)
  r <- do.call(.rf_C, c(list("SX_rf_vimp"), .rf_args(f@trees, f@ntree),
    list(f@n, p, .rm(f@X), f@xtype, ncol(f@Y), .rm(f@Y), f@inbag, v$d, v$value, 1L, 0L, 0L, 4L, p, seq_len(p) - 1L, 0L, 0L, 1L,
         seed = as.double(f@settings$seed), 1L, out = double(p), .seed = f@settings$seed)))
  out <- data.frame(variable = names_x, outcome = "split statistic", importance = r$out)
  class(out) <- c("SurvXImportance", "data.frame")
  attr(out, "info") <- list(type = "split", se = "none", level = level, family = "causal", ensemble = FALSE)
  out
}

# ----------------------------------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------------------------------
.rf_causal_whats <- c("effects", "groups", "covariate", "overlap", "importance")

.rf_causal_figure <- function(x, what, variable = NULL, groups = 4L, level = 0.95) {
  what <- match.arg(what, .rf_causal_whats)
  word <- .rf_effect_word(x)
  ylab <- "estimated effect"
  ate <- average_effect(x, level = level)
  if (what == "importance") return(.rf_fig_importance(importance(x)))
  if (what == "overlap") {
    pn <- paste0(x@treatment, " = ", x@levels)
    o <- order(x@e)
    d <- data.frame(x = x@e[o], y = unlist(lapply(split(seq_along(o), x@W[o]), seq_along), use.names = FALSE)[order(order(x@W[o]))],
                    panel = pn[x@W[o] + 1])
    return(.fig(list(.fl("point", d, colour = .okabe_ito[1L], size = 0.6)),
                "Overlap of the treatment groups", "estimated probability of treatment of every row, by the treatment received",
                "probability of treatment", "rows (ordered)",
                "Both groups should cover the same range. Probabilities near 0 or 1 mean that some rows have no comparable rows in the other group, and their effects rest on extrapolation.",
                panels = pn, common = TRUE))
  }
  if (what == "effects") {
    quiet <- .rf_quiet(predict(x, se.fit = TRUE, level = level)); p <- quiet$value
    o <- order(p$fit, na.last = NA)
    d <- data.frame(x = seq_along(o), y = p$fit[o], lo = p$lower[o], hi = p$upper[o])
    return(.fig(list(.fl("ribbon", d, "band", alpha = 0.2, colour = .okabe_ito[1L]),
                     .fl("hline", data.frame(y = 0), "reference", colour = "grey50", lty = 3),
                     .fl("hline", data.frame(y = ate$estimate), "average", colour = .okabe_ito[2L], lty = 2),
                     .fl("line", d, colour = .okabe_ito[1L])),
                "Estimated effect of every row", word, "row (ordered by estimated effect)", ylab,
                paste0("Out-of-bag estimates with pointwise ", .pct(level), " intervals; dashed: average effect. A sorted curve always slopes: judge heterogeneity by plot(x, \"groups\").", quiet$note)))
  }
  if (what == "groups") {
    G <- .rf_count(groups, "groups", 2L)
    g <- .rf_quantile_groups(x@tau[!is.na(x@tau)], G)
    rows <- which(!is.na(x@tau))
    d <- do.call(rbind, lapply(sort(unique(g)), function(k) {
      a <- average_effect(x, subset = rows[g == k], level = level)
      data.frame(x = k, y = a$estimate, lo = a$lower, hi = a$upper, pred = .sx_reduce("mean", x@tau[rows[g == k]]))
    }))
    pred <- data.frame(x = d$x, y = d$pred, group = "mean of the forest estimates")
    d$group <- "doubly robust average effect"
    return(.fig(list(.fl("hline", data.frame(y = ate$estimate), "average", colour = "grey50", lty = 2),
                     .fl("vbar", d, "interval", size = 1.3), .fl("point", d, size = 1.6), .fl("point", pred, "forest", size = 1.4)),
                "Do the estimated differences hold up?", paste0(word, "; rows grouped by their estimated effect"),
                "group of estimated effect (1 = smallest)", ylab,
                "If the forest finds real differences, the doubly robust averages rise from the first to the last group and their intervals separate. Flat averages: no evidence of different effects. The groups come from the same data, so the check is descriptive, not a test.",
                groups = c("doubly robust average effect", "mean of the forest estimates"),
                xat = list(at = sort(unique(g)), labels = sort(unique(g)))))
  }
  # effect against one covariate
  f <- x@forest
  if (is.null(variable)) { i <- importance(x); variable <- i$variable[which(i$importance == .sx_reduce("max", i$importance))][1L] }
  if (!is.character(variable) || length(variable) != 1L || !variable %in% colnames(f@X))
    stop("variable must be one of: ", paste(colnames(f@X), collapse = ", "), call. = FALSE)
  v <- f@X[, variable]; lv <- f@xlevels[[variable]]
  quiet <- .rf_quiet(predict(x, se.fit = TRUE, level = level)); p <- quiet$value
  xv <- if (is.null(lv)) v else .sx_ew("add", v, 1)
  d <- data.frame(x = xv, y = p$fit, lo = p$lower, hi = p$upper)
  .fig(list(.fl("vbar", d, "interval", colour = .okabe_ito[1L], alpha = 0.15),
            .fl("hline", data.frame(y = ate$estimate), "average", colour = .okabe_ito[2L], lty = 2),
            .fl("point", d, colour = .okabe_ito[1L], size = 0.7, alpha = 0.7)),
       paste0("Estimated effect against ", variable), word, variable, ylab,
       paste0("Every point is one row (out of bag) with its ", .pct(level), " interval; dashed: average effect. Other covariates also differ between the points.", quiet$note),
       xat = if (!is.null(lv)) list(at = seq_along(lv$levels), labels = lv$levels))
}

S7::method(plot, SurvXCausalForest) <- function(x, what = "effects", variable = NULL, groups = 4L, level = 0.95,
                                                title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                                caption = .sx_auto, hide = NULL, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  .sx_check_args()
  .sx_method_cause(list(...), x, "plot()")
  .rf_show(.rf_causal_figure(x, what, variable, groups, level), "base", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth, ...)
  invisible(x)
}
S7::method(autoplot, SurvXCausalForest) <- function(object, what = "effects", variable = NULL, groups = 4L, level = 0.95,
                                                    title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                                    caption = .sx_auto, hide = NULL, colors = NULL, linetypes = NULL, linewidth = 1.6, ...)
  .rf_show(.rf_causal_figure(object, what, variable, groups, level), "gg", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth)
