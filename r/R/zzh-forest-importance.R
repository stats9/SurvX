# Variable importance, minimal depth, partial dependence and proximity of a forest (core: survcore/rforest_est.hpp).
# This file builds the covariate groups and grids and lays the results out.

# ----------------------------------------------------------------------------------------------
# variable importance
# ----------------------------------------------------------------------------------------------
.rf_vimp_types <- c(permute = 0L, random = 1L, anti = 2L, conditional = 3L, split = 4L)

# what the error of the importance is computed from: the terminal values, the response matrix and the error measures.
# measure "brier" of an Event() forest: the integrated Brier score with inverse probability of censoring weights (Graf et al.
# 1999; Gerds and Schumacher 2006 for competing risks) over at most 50 event times of the data of the full forest.
.rf_target <- function(f, measure, times = NULL) {
  if (measure != "brier" || !f@family %in% c("survival", "competing")) {
    v <- .rf_main(f)
    if (f@family == "classification" && measure != "brier") v$value <- .rf_decide(f, v$value)
    return(list(v = v, Y = .rf_Yfit(f), specs = .rf_specs(f, measure)))
  }
  surv <- f@family == "survival"
  nt <- length(times); n <- f@n; K <- if (surv) 1L else f@ncause
  w <- .C("SX_ipcw_weights", as.integer(n), as.double(f@time), as.integer(f@status), 0L, 0L, double(1), 0L, integer(1),
          as.integer(nt), as.double(times), W = double(n * nt), gown = double(n), 0L, double(1), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  if (w$rc == -7L) stop("measure = \"brier\": no subject is followed beyond the last time, so its weight is infinite", call. = FALSE)
  .sx_rc(w$rc, "inverse probability of censoring weights")
  Y <- do.call(cbind, lapply(seq_len(K), function(k)
    matrix(.rf_C("SX_rf_brier_data", n, as.double(f@time), as.integer(f@status), k, nt, as.double(times), w$W, as.integer(surv),
                 out = double(2L * n * nt))$out, n, 2L * nt, byrow = TRUE)))
  specs <- lapply(seq_len(K), function(k)
    list(spec = c(5L, (k - 1L) * nt, (k - 1L) * 2L * nt, nt, k),
         label = paste0("integrated Brier score", if (!surv) paste0(", cause ", k))))
  list(v = .rf_values(f, if (surv) 1L else 2L, grid = times), Y = Y, specs = specs)
}

# the family code under which the trees of a forest are grown
.rf_kind <- function(f) if (f@splitrule == "quantile") "moment" else
  switch(f@family, pseudo = if (length(f@ytype) > 1L) "multivariate" else "regression", ordinal = "regression", f@family)

# the times of the integrated Brier score: the event times, or 50 of their quantiles
.rf_brier_times <- function(f) {
  ev <- sort(unique(f@time[f@status > 0L]))
  if (length(ev) <= 50L) ev else unique(.sx_quantile(f@time[f@status > 0L], .sx_ew("div", seq_len(50L), 51), type = 1L))
}

# one call of the core: groups x error measures
.rf_vimp_once <- function(f, type, tg, group, ngroup, cond, ensemble, seed) {
  v <- tg$v; specs <- tg$specs
  p <- ncol(f@X); ns <- if (type == "split") 1L else length(specs)
  sp <- unlist(lapply(specs, `[[`, "spec"))
  oc <- .rf_opt(cond)
  X <- if (is.null(f@extra$imputed)) f@X else f@extra$imputed
  r <- .with_seed(seed, do.call(.rf_C, c(list("SX_rf_vimp"), .rf_args(f@trees, f@ntree),
    list(f@n, p, .rm(X), f@xtype, ncol(tg$Y), .rm(tg$Y), f@inbag, v$d, v$value, length(specs), 1L, as.integer(sp),
         .rf_vimp_types[[type]], as.integer(ngroup), as.integer(group), oc[[1L]], oc[[2L]], as.integer(ensemble),
         seed = as.double(seed), f@settings$threads, out = double(as.double(ngroup) * ns), .seed = seed))))
  out <- matrix(r$out, ngroup, ns, byrow = TRUE)
  out[is.nan(out)] <- NA_real_
  out
}

#' Variable importance of a random forest
#'
#' @description
#' The increase of the out-of-bag error when a covariate is disturbed. A value near zero or negative means that the
#' covariate does not help prediction; values are on the scale of the error measure.
#'
#' \strong{Use it when} you want to know which covariates a forest relies on. It does not give the direction of an
#' effect (see \code{\link{partial_dependence}}) and is not a test.
#'
#' \strong{Use something else when} you want the shape of an effect (\code{\link{partial_dependence}}), a view that does
#' not depend on an error measure (\code{\link{min_depth}}), or a test of a covariate in a model (\code{\link{cox}},
#' \code{\link{fg}}).
#' @param object a forest of \code{\link{rforest}}.
#' @param type \code{"permute"} (Breiman 2001): the values are permuted; \code{"random"} and \code{"anti"} (Ishwaran
#'   2007): at splits of the covariate a case goes to a random or to the opposite daughter; \code{"conditional"}
#'   (Strobl et al. 2008): permutation within cells of the other covariates; \code{"split"}: the sum of the split
#'   statistics; \code{"holdout"} (Lu and Ishwaran 2018): error of a forest grown without the covariate minus that of
#'   the forest.
#' @param se \code{"none"}; \code{"delete_d"}: delete-d jackknife; \code{"subsample"}: the subsampling estimator;
#'   \code{"bootstrap"}: the .164 bootstrap (all of Ishwaran and Lu 2019). Each grows \code{B} further forests; the
#'   first two on subsamples of \eqn{n^{3/4}} rows (their sec. 4.3).
#' @param B number of further forests of \code{se}.
#' @param groups optional named list of covariate names: the covariates of a group are disturbed together.
#' @param measure error measure. \code{"default"}: one minus Harrell's C (survival, competing risks), the mean squared
#'   error (numbers), the misclassification (classes) or, with \code{class_rule = "rfq"} or balanced sampling, one minus
#'   the geometric mean of the class rates. \code{"brier"}: the Brier score; for survival and competing risks the
#'   integrated Brier score with inverse probability of censoring weights over the event times (at most 50; Graf et al.
#'   1999; Gerds and Schumacher 2006), which measures the predicted probabilities and not only their order.
#'   \code{"gmean"}: one minus the geometric mean of the class rates.
#' @param condition for \code{type = "conditional"}: a named list, the covariates that condition each covariate;
#'   default all others.
#' @param ensemble \code{TRUE}: error of the disturbed ensemble; \code{FALSE}: mean over the trees (Breiman-Cutler).
#' @param level level of the confidence intervals.
#' @param seed seed of the permutations; default that of the forest.
#' @param ... not used.
#' @section Interpreting the result:
#' \code{importance = 0.05} with the default error of a survival forest means that disturbing the covariate raises one minus
#' Harrell's C by 0.05, for example from 0.30 to 0.35. With correlated covariates each one can replace the others, so all of
#' them can look unimportant: disturb them together with \code{groups}. An interval that holds 0 does not show that the
#' covariate has no effect.
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{importance needs out-of-bag rows: ...}}{grow the forest with \code{sample = "subsample"} or
#'     \code{"bootstrap"}.}
#'   \item{\dQuote{an unsupervised forest has no response, so no error to increase; use proximity()}}{use
#'     \code{\link{proximity}}.}
#'   \item{\dQuote{se is not available for type = "split"} (or \code{"holdout"})}{choose another \code{type}.}
#'   \item{\dQuote{standard errors of the importance are not available with id, cluster or an ordinal response}}{use
#'     \code{se = "none"}.}
#'   \item{\dQuote{measure = "gmean" is for classes}}{it needs a factor response.}
#' }
#'
#' @section Works with:
#' \code{print()}, \code{plot()} and \code{ggplot2::autoplot()} of the result; \code{plot(fit, "importance")} and
#' \code{plot(fit, "map")} of the forest. A causal forest has the split importance only.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return A data frame of class \code{SurvXImportance} with the columns \code{variable}, \code{outcome},
#'   \code{importance} and, with \code{se}, \code{se}, \code{lower}, \code{upper}; it has a \code{plot()} method.
#' @references
#' Breiman L (2001). Random forests. Machine Learning 45:5-32.
#'
#' Gerds TA, Schumacher M (2006). Consistent estimation of the expected Brier score in general survival models with right-censored event times. Biometrical Journal 48:1029-1040.
#'
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999). Assessment and comparison of prognostic classification schemes for survival data. Statistics in Medicine 18:2529-2545.
#'
#' Ishwaran H (2007). Variable importance in binary regression trees and forests. Electronic Journal of Statistics 1:519-537.
#'
#' Ishwaran H, Lu M (2019). Standard errors and confidence intervals for variable importance in random forest regression, classification, and survival. Statistics in Medicine 38:558-582.
#'
#' Lu M, Ishwaran H (2018). A prediction-based alternative to P values in regression models. Journal of Thoracic and Cardiovascular Surgery 155:1130-1136.
#'
#' Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. BMC Bioinformatics 9:307.
#'
#' All references: \code{sx_references("rforest")}.
#' @seealso \code{\link{rforest}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
#' d$y <- d$x1 + d$x2^2 + rnorm(200)
#' f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
#' v <- importance(f)
#' v
#' plot(v)
#' @export
importance <- S7::new_generic("importance", "object", function(object, ..., type = c("permute", "random", "anti", "conditional", "split", "holdout"),
                                                               se = c("none", "delete_d", "subsample", "bootstrap"), B = 100L, groups = NULL,
                                                               measure = c("default", "brier", "gmean"), condition = NULL,
                                                               ensemble = TRUE, level = 0.95, seed = NULL) { .sx_check_args(); S7::S7_dispatch() })

S7::method(importance, SurvXForest) <- function(object, ..., type = c("permute", "random", "anti", "conditional", "split", "holdout"),
                                                se = c("none", "delete_d", "subsample", "bootstrap"), B = 100L, groups = NULL,
                                                measure = c("default", "brier", "gmean"), condition = NULL,
                                                ensemble = TRUE, level = 0.95, seed = NULL) {
  .sx_check_args()
  f <- object
  type <- match.arg(type); se <- match.arg(se); measure <- match.arg(measure)
  if (f@family == "unsupervised") stop("an unsupervised forest has no response, so no error to increase; use proximity()", call. = FALSE)
  if (f@settings$sample == "none") stop("importance needs out-of-bag rows: grow the forest with sample = \"subsample\" or \"bootstrap\"", call. = FALSE)
  if (!is.null(f@id) && type == "holdout") stop("holdout importance is not available with id", call. = FALSE)
  names_x <- colnames(f@X); p <- length(names_x)
  if (is.null(groups)) { group <- seq_len(p) - 1L; gn <- names_x }
  else {
    if (!is.list(groups) || is.null(names(groups)) || !all(nzchar(names(groups)))) stop("groups must be a named list of covariate names", call. = FALSE)
    if (type == "split") stop("groups are not used with type = \"split\"", call. = FALSE)
    bad <- setdiff(unlist(groups), names_x)
    if (length(bad)) stop("not covariates of the forest: ", paste(bad, collapse = ", "), call. = FALSE)
    if (anyDuplicated(unlist(groups))) stop("a covariate can be in one group only", call. = FALSE)
    gn <- names(groups); group <- rep(-1L, p)
    for (g in seq_along(groups)) group[match(groups[[g]], names_x)] <- g - 1L
  }
  ngroup <- length(gn)
  cond <- NULL
  if (type == "conditional") {
    cond <- matrix(1L, p, p, dimnames = list(names_x, names_x))
    diag(cond) <- 0L
    if (!is.null(condition)) {
      if (!is.list(condition) || !all(names(condition) %in% names_x) || !all(unlist(condition) %in% names_x))
        stop("condition must be a named list: covariate = the covariates that condition it", call. = FALSE)
      for (v in names(condition)) { cond[v, ] <- 0L; cond[v, condition[[v]]] <- 1L; cond[v, v] <- 0L }
    }
    cond <- as.integer(t(cond))
  } else if (!is.null(condition)) stop("condition is used with type = \"conditional\"", call. = FALSE)
  if (measure == "gmean" && !any(f@ytype >= 2L)) stop("measure = \"gmean\" is for classes", call. = FALSE)
  times <- if (measure == "brier" && f@family %in% c("survival", "competing")) .rf_brier_times(f)
  target <- function(f) .rf_target(f, measure, times)
  tg <- target(f)
  labels <- vapply(tg$specs, `[[`, "", "label")
  given <- if (is.null(seed)) "forest" else TRUE
  if (is.null(seed)) seed <- f@settings$seed
  else seed <- .resolve_seed(seed, f@settings$rng)
  holdout <- function(f) {
    X <- if (is.null(f@extra$imputed)) f@X else f@extra$imputed
    tg <- target(f); specs <- tg$specs
    out <- matrix(NA_real_, ngroup, length(specs))
    full <- .rf_average(f, tg$v, f@leaf, f@n, oob = TRUE)$out
    for (g in seq_len(ngroup)) {
      keep <- group != g - 1L
      if (!any(keep)) stop("holdout: a group holds every covariate", call. = FALSE)
      s <- f@settings; s$mtry <- min(s$mtry, sum(keep)); s$oblique <- min(s$oblique, max(2L, sum(keep)))
      o <- .rf_options(s, f@ncause, probs = s$probs)
      kind <- .rf_kind(f)
      Xk <- X[, keep, drop = FALSE]
      Yk <- if (f@family == "ordinal") matrix(f@extra$ordinal$score[as.integer(f@Y[, 1L]) + 1L]) else f@Y
      gk <- .rf_grow(.rf_family_codes[[kind]], .rf_rules[[f@splitrule]], Xk, f@xtype[keep], Yk, f@ytype, f@ntree, o$ip, o$dp,
                     f@id, f@cluster, f@weights, if (f@family == "competing") rep(1, f@ncause), s$threads, s$seed)
      h <- f
      h@X <- Xk; h@xtype <- f@xtype[keep]; h@trees <- gk$trees; h@inbag <- gk$inbag
      h@leaf <- .rf_apply(gk$trees, f@ntree, Xk, f@xtype[keep], s$threads)
      h@extra$imputed <- NULL
      tw <- target(h)
      wo <- .rf_average(h, tw$v, h@leaf, h@n, oob = TRUE)$out
      wo[is.na(wo)] <- NaN; fu <- full; fu[is.na(fu)] <- NaN
      for (k in seq_along(specs)) {
        sp <- specs[[k]]$spec
        out[g, k] <- .rf_C("SX_rf_holdout", f@n, ncol(wo), .rm(wo), ncol(fu), .rm(fu), ncol(tg$Y), .rm(tg$Y), sp[1L], sp[2L], sp[3L],
                           sp[4L], sp[5L], out = double(1))$out
      }
    }
    out
  }
  one <- function(f, seed) if (type == "holdout") holdout(f) else .rf_vimp_once(f, type, target(f), group, ngroup, cond, ensemble, seed)
  full <- one(f, seed)
  if (type == "split") labels <- "split statistic"
  out <- data.frame(variable = rep(gn, length(labels)), outcome = rep(labels, each = ngroup), importance = as.double(full))
  if (se != "none") {
    if (type %in% c("split", "holdout")) stop("se is not available for type = \"", type, "\"", call. = FALSE)
    if (!is.null(f@id) || !is.null(f@cluster) || f@family == "ordinal")
      stop("standard errors of the importance are not available with id, cluster or an ordinal response", call. = FALSE)
    B <- .rf_count(B, "B", 10L)
    n <- f@n
    b <- if (se == "bootstrap") n else .rf_count(.sx_ew("ceiling", .sx_ew("pow", n, 0.75)), "b")   # Ishwaran & Lu (2019), sec. 4.3
    sub <- array(NA_real_, c(B, ngroup, ncol(full)))
    X <- if (is.null(f@extra$imputed)) f@X else f@extra$imputed
    for (k in seq_len(B)) {
      s_k <- .seed_plus(f@settings$seed, k)
      rows <- if (se == "bootstrap") .sx_resample(n, 1L, s_k)[1L, ]
              else which(.sx_folds(rep(0L, n), n, s_k) <= b)
      o <- .rf_options(f@settings, f@ncause, probs = f@settings$probs)
      kind <- .rf_kind(f)
      h <- f
      h@X <- X[rows, , drop = FALSE]; h@Y <- f@Y[rows, , drop = FALSE]; h@n <- length(rows)
      if (!is.null(f@time)) { h@time <- f@time[rows]; h@status <- f@status[rows] }
      gk <- .rf_grow(.rf_family_codes[[kind]], .rf_rules[[f@splitrule]], h@X, f@xtype, h@Y, f@ytype, f@ntree, o$ip, o$dp,
                     NULL, NULL, if (!is.null(f@weights)) f@weights[rows], if (f@family == "competing") rep(1, f@ncause),
                     f@settings$threads, s_k)
      h@trees <- gk$trees; h@inbag <- gk$inbag; h@extra$imputed <- NULL
      h@leaf <- .rf_apply(gk$trees, f@ntree, h@X, f@xtype, f@settings$threads)
      if (f@family %in% c("survival", "competing")) {
        h@utimes <- sort(unique(h@time)); h@ucount <- as.double(tabulate(match(h@time, h@utimes), length(h@utimes)))
      }
      sub[k, , ] <- one(h, s_k)
    }
    var <- matrix(NA_real_, ngroup, ncol(full))
    for (s in seq_len(ncol(full))) {
      M <- matrix(sub[, , s], B, ngroup)
      M[is.na(M)] <- NaN
      var[, s] <- .rf_C("SX_rf_vimp_variance", B, ngroup, .rm(M), 1L, as.double(full[, s]), n, as.integer(b),
                        as.integer(se == "delete_d"), var = double(ngroup))$var
    }
    lim <- .rf_limits(out$importance, as.double(var), level)
    out$se <- lim$se; out$lower <- lim$lower; out$upper <- lim$upper
  }
  class(out) <- c("SurvXImportance", "data.frame")
  attr(out, "info") <- list(type = type, se = se, level = level, family = f@family, ensemble = ensemble)
  attr(out, "seed") <- as.integer(seed)
  .sx_record(out, "importance", list2env(list(type = type, se = se, level = level, ensemble = ensemble, seed = seed)), character(), given)
}

# ----------------------------------------------------------------------------------------------
# minimal depth
# ----------------------------------------------------------------------------------------------
#' Minimal depth of the covariates of a forest
#'
#' @description
#' The depth, averaged over the trees, at which a covariate splits a node for the first time (Ishwaran et al. 2010).
#' Covariates that split close to the root (small depth) matter; those below the threshold are selected.
#'
#' \strong{Use it when} you want a second view of the importance that does not depend on the error measure.
#'
#' \strong{Use something else when} you want the size of the loss of accuracy (\code{\link{importance}}) or the shape of
#' an effect (\code{\link{partial_dependence}}).
#' @param object a forest of \code{\link{rforest}}.
#' @param ... not used.
#' @section Interpreting the result:
#' Depth 0 is the root: a covariate with mean depth 1.2 is typically used in the first or second split; one with a depth
#' above the threshold (the mean depth expected for a covariate without effect) is not selected. The threshold is a rule of
#' thumb and not a test at a stated error rate.
#'
#' @section Messages and common problems:
#' The function takes any forest of \code{\link{rforest}} and has no messages of its own.
#'
#' @section Works with:
#' \code{print()}, \code{plot()} and \code{ggplot2::autoplot()} of the result; \code{plot(fit, "depth")} and
#' \code{plot(fit, "map")} of the forest; \code{summary()} of a forest lists the covariates by minimal depth.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return A data frame of class \code{SurvXDepth} with \code{variable}, \code{depth} and \code{selected}; the
#'   threshold is its attribute \code{threshold}.
#' @references
#' Ishwaran H, Kogalur UB, Gorodeski EZ, Minn AJ, Lauer MS (2010). High-dimensional variable selection for survival data. Journal of the American Statistical Association 105:205-217.
#'
#' All references: \code{sx_references("rforest")}.
#' @seealso \code{\link{rforest}}, \code{\link{importance}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
#' d$y <- d$x1 + d$x2^2 + rnorm(200)
#' f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
#' min_depth(f)
#' @export
min_depth <- S7::new_generic("min_depth", "object", function(object, ...) S7::S7_dispatch())
S7::method(min_depth, SurvXForest) <- function(object, ...) {
  .sx_check_args()
  f <- object; p <- ncol(f@X)
  r <- do.call(.rf_C, c(list("SX_rf_min_depth"), .rf_args(f@trees, f@ntree), list(p, depth = double(p), threshold = double(1))))
  out <- data.frame(variable = colnames(f@X), depth = r$depth, selected = .sx_cmp("le", r$depth, r$threshold))
  class(out) <- c("SurvXDepth", "data.frame")
  attr(out, "threshold") <- r$threshold
  out
}

# ----------------------------------------------------------------------------------------------
# partial dependence
# ----------------------------------------------------------------------------------------------
# what is averaged: one column per time (survival families) or per response column
.rf_pd_values <- function(f, type, times, cause) {
  if (f@family %in% c("survival", "competing")) {
    if (is.null(times)) times <- .sx_signif(.sx_quantile(f@time[f@status > 0L], 0.5), 3L)
    if (!is.numeric(times) || !length(times) || any(times < 0)) stop("times must be non-negative numbers", call. = FALSE)
    times <- sort(unique(as.double(times)))
    if (f@family == "survival") {
      v <- .rf_values(f, if (type == "chf") 0L else 1L, grid = times)
    } else {
      cause <- .rf_count(cause %||% 1L, "cause")
      if (cause > f@ncause) stop("cause must be between 1 and ", f@ncause, call. = FALSE)
      v <- .rf_values(f, 2L, grid = times)
      M <- matrix(v$value, ncol = v$d, byrow = TRUE)[, (cause - 1L) * length(times) + seq_along(times), drop = FALSE]
      v <- list(value = .rm(M), d = length(times))
    }
    return(list(v = v, names = format(times, trim = TRUE), times = times, cause = cause,
                ylab = if (f@family == "competing") paste0("cumulative incidence of cause ", cause)
                       else if (type == "chf") "cumulative hazard" else if (type == "risk") "risk of the event" else "survival probability",
                complement = f@family == "survival" && type == "risk"))
  }
  v <- .rf_values(f, 6L)
  nm <- if (f@family == "classification") f@ylevels[[1L]]
        else if (f@family == "multivariate") unlist(lapply(seq_along(f@ytype), function(j)
          if (f@ytype[j] >= 2L) paste0(f@ynames[j], ":", f@ylevels[[j]]) else f@ynames[j]))
        else f@ynames
  list(v = v, names = nm, times = NULL, cause = NULL,
       ylab = switch(f@family, classification = "class probability", ordinal = "score of the ordered classes",
                     pseudo = "pseudo-value of the cumulative incidence", f@ynames[1L]), complement = FALSE)
}

# grid of one covariate: the levels of a factor, else quantiles of the observed values
.rf_xgrid <- function(f, j, ngrid) {
  x <- f@X[, j]; x <- x[!is.na(x)]
  lv <- f@xlevels[[colnames(f@X)[j]]]
  if (!is.null(lv)) return(list(x = seq_along(lv$levels) - 1L, label = factor(lv$levels, levels = lv$levels)))
  u <- sort(unique(x))
  g <- if (length(u) <= ngrid) u else unique(.sx_quantile(x, .sx_seq(0.02, 0.98, ngrid), type = 1L))
  list(x = g, label = g)
}

.rf_pd_core <- function(f, v, X, j, xgrid, ice) {
  n <- nrow(X); p <- ncol(X); ng <- length(xgrid); d <- v$d
  r <- do.call(.rf_C, c(list("SX_rf_partial"), .rf_args(f@trees, f@ntree),
    list(n, p, .rm(X), f@xtype, d, v$value, as.integer(j - 1L), ng, as.double(xgrid), f@settings$threads, out = double(as.double(ng) * d),
         as.integer(ice), ice = double(if (ice) as.double(ng) * n * d else 1L))))
  out <- matrix(r$out, ng, d, byrow = TRUE); out[is.nan(out)] <- NA_real_
  list(out = out, ice = if (ice) array(r$ice, c(d, n, ng)))
}

#' Partial dependence and individual conditional expectation of a forest
#'
#' @description
#' The prediction of the forest averaged over the rows while one covariate (or two) is set to the values of a grid
#' (Friedman 2001); with \code{ice = TRUE} also the curve of every row (Goldstein et al. 2015). Where the individual
#' curves are not parallel, the covariate interacts with others.
#'
#' \strong{Use it when} you want to see the shape of the effect the forest has learnt. With strongly correlated
#' covariates some grid points describe rows that do not occur; read the rug of the observed values.
#'
#' \strong{Use something else when} you want to rank the covariates (\code{\link{importance}},
#' \code{\link{min_depth}}) or the effect of a treatment with a causal reading (\code{\link{causal_forest}},
#' \code{\link{adjusted_risk}}).
#' @param object a forest of \code{\link{rforest}}.
#' @param variable one or two covariate names.
#' @param times horizons of a survival forest; default the median event time.
#' @param cause one cause (a whole number, 1 or larger) of a competing-risks forest.
#' @param type \code{"survival"}, \code{"risk"} or \code{"chf"} (survival forests).
#' @param ngrid number of grid points of a numeric covariate.
#' @param ice \code{TRUE}: keep the curves of the rows (at most \code{max_ice}; one covariate).
#' @param max_ice largest number of rows used for the individual curves.
#' @param ... not used.
#' @section Interpreting the result:
#' A value of 0.30 of a risk curve at \code{x = 2} is the average predicted risk if every subject of the data had the value 2
#' and kept the other covariates. It describes the fitted forest, not what would happen if the covariate were changed. Flat
#' parts at both ends are the behaviour of trees outside the dense part of the data.
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{variable must be one or two of: ...}}{the name is not a covariate of the forest.}
#'   \item{\dQuote{partial dependence needs complete covariates}}{grow the forest with \code{na_action = "impute"}.}
#'   \item{\dQuote{an unsupervised forest has no response to show; use proximity()}}{use \code{\link{proximity}}.}
#' }
#'
#' @section Works with:
#' \code{print()}, \code{plot()}, \code{ggplot2::autoplot()} and \code{as.data.frame()} of the result;
#' \code{plot(fit, "partial")} and \code{plot(fit, "surface")} of the forest.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXPartial} with a \code{plot()} method and \code{as.data.frame()}.
#' @references
#' Friedman JH (2001). Greedy function approximation: a gradient boosting machine. Annals of Statistics 29:1189-1232.
#'
#' Goldstein A, Kapelner A, Bleich J, Pitkin E (2015). Peeking inside the black box: visualizing statistical learning with plots of individual conditional expectation. Journal of Computational and Graphical Statistics 24:44-65.
#'
#' All references: \code{sx_references("rforest")}.
#' @seealso \code{\link{rforest}}, \code{\link{importance}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
#' d$y <- d$x1 + d$x2^2 + rnorm(200)
#' f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
#' p <- partial_dependence(f, variable = "x2", ice = TRUE)
#' plot(p)
#' @export
partial_dependence <- S7::new_generic("partial_dependence", "object", function(object, ..., variable, times = NULL, cause = NULL,
                                      type = c("survival", "risk", "chf"), ngrid = 25L, ice = FALSE, max_ice = 200L) S7::S7_dispatch())

S7::method(partial_dependence, SurvXForest) <- function(object, ..., variable, times = NULL, cause = NULL,
                                                        type = c("survival", "risk", "chf"), ngrid = 25L, ice = FALSE, max_ice = 200L) {
  .sx_check_args()
  if (!is.null(cause)) { .sx_check_domain("cause", cause); if (length(cause) != 1L) stop("cause must be one whole number, 1 or larger", call. = FALSE) }
  f <- object; type <- match.arg(type)
  if (f@family == "unsupervised") stop("an unsupervised forest has no response to show; use proximity()", call. = FALSE)
  names_x <- colnames(f@X)
  if (missing(variable) || !is.character(variable) || !length(variable) %in% 1:2 || !all(variable %in% names_x))
    stop("variable must be one or two of: ", paste(names_x, collapse = ", "), call. = FALSE)
  ngrid <- .rf_count(ngrid, "ngrid", 2L)
  pv <- .rf_pd_values(f, type, times, cause)
  X <- if (is.null(f@extra$imputed)) f@X else f@extra$imputed
  if (anyNA(X)) stop("partial dependence needs complete covariates", call. = FALSE)
  j <- match(variable, names_x)
  g1 <- .rf_xgrid(f, j[1L], ngrid)
  finish <- function(M) if (pv$complement) .sx_ew("complement", M) else M
  res <- list(variable = variable, outcomes = pv$names, times = pv$times, cause = pv$cause, ylab = pv$ylab, family = f@family,
              x = g1$label, observed = f@X[, j[1L]], factor = !is.null(f@xlevels[[variable[1L]]]))
  if (length(variable) == 2L) {
    g2 <- .rf_xgrid(f, j[2L], min(ngrid, 15L))
    surf <- array(NA_real_, c(length(g1$x), length(g2$x), length(pv$names)))
    for (k in seq_along(g2$x)) {
      X2 <- X; X2[, j[2L]] <- g2$x[k]
      surf[, k, ] <- finish(.rf_pd_core(f, pv$v, X2, j[1L], g1$x, FALSE)$out)
    }
    res <- c(res, list(y = g2$label, surface = surf, observed2 = f@X[, j[2L]], factor2 = !is.null(f@xlevels[[variable[2L]]])))
  } else {
    rows <- if (ice && f@n > max_ice) unique(round(.sx_seq(1, f@n, .rf_count(max_ice, "max_ice", 2L)))) else seq_len(f@n)
    r <- .rf_pd_core(f, pv$v, X, j[1L], g1$x, FALSE)
    res$average <- finish(r$out)
    if (ice) {
      ri <- .rf_pd_core(f, pv$v, X[rows, , drop = FALSE], j[1L], g1$x, TRUE)$ice
      res$ice <- finish(ri)
    }
  }
  class(res) <- "SurvXPartial"
  res
}

#' @export
as.data.frame.SurvXPartial <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (!is.null(x$surface)) {
    g <- expand.grid(x = x$x, y = x$y, outcome = x$outcomes, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    g$value <- as.double(x$surface)
    names(g)[1:2] <- x$variable
  } else {
    g <- expand.grid(x = x$x, outcome = x$outcomes, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    g$value <- as.double(x$average)
    names(g)[1L] <- x$variable
  }
  g
}

#' @export
print.SurvXPartial <- function(x, ...) {
  cat("Partial dependence of the ", x$ylab, " on ", paste(x$variable, collapse = " and "),
      if (!is.null(x$times)) paste0(" (time ", paste(x$outcomes, collapse = ", "), ")"), "\n", sep = "")
  print(utils::head(as.data.frame(x), 12L), row.names = FALSE)
  cat("Use plot() for the figure.\n")
  invisible(x)
}

# ----------------------------------------------------------------------------------------------
# proximity
# ----------------------------------------------------------------------------------------------
#' Proximities of the rows of a forest
#'
#' @description
#' The share of the trees in which two rows fall in the same terminal node (Breiman 2001; Shi and Horvath 2006).
#'
#' \strong{Use it when} you want to see which rows the forest treats as alike, for example to cluster them.
#'
#' \strong{Use something else when} you want predictions (\code{predict()} of \code{\link{rforest}}); the weights of
#' the training rows behind a prediction are \code{predict(type = "weights")} of a regression forest.
#' @param object a forest of \code{\link{rforest}}.
#' @param oob \code{TRUE}: only the trees in which both rows are out of bag.
#' @param ... not used.
#' @section Interpreting the result:
#' \code{P[i, j] = 0.4}: rows \code{i} and \code{j} reach the same terminal node in 40 percent of the trees. \code{1 - P} can
#' be used as a distance for clustering or scaling. The values depend on \code{nodesize}: larger nodes give larger
#' proximities.
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{proximity() gives an n x n matrix; it is limited to 20000 rows}}{use a sample of the rows.}
#' }
#'
#' @section Works with:
#' \code{stats::hclust()}, \code{stats::cmdscale()} and other functions of distances; \code{plot(fit, "proximity")}.
#' @return A symmetric \code{n x n} matrix; for an unsupervised forest of the observed rows.
#' @references
#' Breiman L (2001). Random forests. Machine Learning 45:5-32.
#'
#' Shi T, Horvath S (2006). Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics 15:118-138.
#'
#' All references: \code{sx_references("rforest")}.
#' @seealso \code{\link{rforest}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
#' d$y <- d$x1 + d$x2^2 + rnorm(200)
#' f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
#' P <- proximity(f)
#' dim(P)
#' @export
proximity <- S7::new_generic("proximity", "object", function(object, ..., oob = FALSE) S7::S7_dispatch())
S7::method(proximity, SurvXForest) <- function(object, ..., oob = FALSE) {
  .sx_check_args()
  f <- object
  n <- f@n
  if (n > 20000L) stop("proximity() gives an n x n matrix; it is limited to 20000 rows", call. = FALSE)
  r <- .rf_C("SX_rf_proximity", n, f@ntree, f@leaf, f@inbag, as.integer(oob), f@settings$threads, prox = double(as.double(n) * n))
  P <- matrix(r$prox, n, n, byrow = TRUE)
  P[is.nan(P)] <- NA_real_
  if (f@family == "unsupervised") { k <- seq_len(n %/% 2L); P <- P[k, k] }
  P
}
