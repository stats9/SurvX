# Random forests (plan R8d, ADR-019; design note R8D_FOREST_DESIGN.md). All numerical work is in the C++ core
# (sc_rf_*, survcore/rforest.hpp, rforest_est.hpp, rforest_ext.hpp): this file prepares the data, lays the trees out,
# builds the object and formats predictions. Sources of every method are listed in the core and in sx_references("rforest").

SurvXForest <- S7::new_class("SurvXForest", package = "SurvX",
  properties = list(
    model_call = S7::class_any, terms = S7::class_any, family = S7::class_character, splitrule = S7::class_character,
    X = S7::class_any,                # n x p numeric, NaN missing; factors as codes 0 .. k - 1
    xtype = S7::class_integer,        # 0 numeric, 1 ordered, k >= 2 nominal with k levels
    xlevels = S7::class_any,          # levels of the factor covariates
    Y = S7::class_any,                # n x q response matrix
    ytype = S7::class_integer, ylevels = S7::class_any, ynames = S7::class_character,
    time = S7::class_any, status = S7::class_any, weights = S7::class_any, cluster = S7::class_any, id = S7::class_any,
    n = S7::class_integer, ncause = S7::class_integer,
    trees = S7::class_any,            # flat arrays of the trees (sc_rf_grow)
    ntree = S7::class_integer,
    inbag = S7::class_integer,        # ntree x n codes, tree after tree: 0 out of bag, > 0 used, < 0 estimation sample
    leaf = S7::class_integer,         # n x ntree terminal nodes of the training rows, row after row
    grid = S7::class_numeric,         # time grid of the survival curves
    utimes = S7::class_numeric, ucount = S7::class_numeric,   # distinct times and their numbers (mortality)
    settings = S7::class_list,        # resolved arguments
    oob = S7::class_any,              # out-of-bag predictions of the training rows
    error = S7::class_any,            # out-of-bag error, one per outcome column
    extra = S7::class_list,           # ordinal borders, unsupervised data, imputed values
    entry = S7::new_property(getter = function(self)      # entry times, NULL without delayed entry: the third column of the response
      if (self@family %in% c("survival", "competing") && NCOL(self@Y) >= 3L) as.double(self@Y[, 3L]))
  ))

.rf_rules <- c(logrank = 0L, logrankscore = 1L, maxstat = 2L, cindex = 3L, bs.gradient = 4L, conserve = 5L, gray = 6L,
               logrankcr = 7L, variance = 8L, gini = 9L, hellinger = 10L, covariance = 11L, ctree = 12L, quantile = 8L)
.rf_family_codes <- c(survival = 0L, competing = 1L, regression = 2L, classification = 3L, multivariate = 4L, moment = 5L)
.rf_family_names <- c(survival = "survival forest", competing = "competing-risks forest", regression = "regression forest",
                      classification = "classification forest", ordinal = "ordinal forest", multivariate = "multivariate forest",
                      unsupervised = "unsupervised forest", quantile = "quantile forest", pseudo = "pseudo-value forest")

# ----------------------------------------------------------------------------------------------
# core calls
# ----------------------------------------------------------------------------------------------
# .C call of a forest function; `rc` (and `use_r`, for functions that draw random numbers) are appended
.rf_C <- function(.name, ..., .what = "random forest", .seed = NULL) {
  fn <- getNativeSymbolInfo(.name, PACKAGE = "SurvX")[["address"]]       # the registered routine of that name
  tail <- if (is.null(.seed)) list(rc = integer(1), NAOK = TRUE)
          else list(rc = integer(1), use_r = as.integer(!.seed_core(.seed)), NAOK = TRUE)
  r <- do.call(.C, c(list(fn), list(...), tail))
  if (.name != "SX_rf_sid_count") .sx_rc(r$rc, .what)
  r
}

# an optional array: flag and values
.rf_opt <- function(x, mode = "integer") if (is.null(x)) list(0L, vector(mode, 1L)) else list(1L, as.vector(x, mode))

# the forest arguments of the core, in the order of the signatures
.rf_args <- function(tr, ntree) {
  list(as.integer(ntree), tr$tree_start, tr$var, tr$left, tr$right, tr$coef_start, tr$coef_n, tr$level_start,
       1L, tr$coef_var, tr$cut, tr$miss, tr$gain, 1L, tr$coef_val, 1L, tr$level_bits)
}

# grow ntree trees in blocks (bounded buffers); the random numbers do not depend on the block size
.rf_grow <- function(family, rule, X, xtype, Y, ytype, ntree, ip, dp, id = NULL, cluster = NULL, w = NULL, cause_w = NULL,
                     threads = 1L, seed) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  group <- ip[8L]; oblique <- ip[10L]
  block <- max(group, 16L %/% group * group)
  words <- if (any(xtype >= 2L)) (max(xtype) - 1L) %/% 32L + 1L else 0L
  starts <- seq.int(0L, ntree - 1L, by = block)
  parts <- .with_seed(seed, lapply(starts, function(b0) {
    nb <- min(block, ntree - b0)
    cap_node <- as.integer(min(.Machine$integer.max, 2 * as.double(n) * nb))
    cap_coef <- if (oblique > 0L) as.integer(min(.Machine$integer.max, as.double(n) * nb * oblique)) else 1L
    cap_bits <- if (words > 0L) as.integer(min(.Machine$integer.max, as.double(n) * nb * words)) else 1L
    oi <- .rf_opt(id); oc <- .rf_opt(cluster); ow <- .rf_opt(w, "double"); ocw <- .rf_opt(cause_w, "double")
    r <- .rf_C("SX_rf_grow", as.integer(family), as.integer(rule), n, p, q, .rm(X), as.integer(xtype), .rm(Y), as.integer(ytype),
               oi[[1L]], oi[[2L]], oc[[1L]], oc[[2L]], ow[[1L]], ow[[2L]], ocw[[1L]], ocw[[2L]], as.integer(ip), as.double(dp),
               as.integer(b0), as.integer(nb), seed = as.double(seed), as.integer(threads), cap_node, cap_coef, cap_bits,
               tree_start = integer(nb + 1L), var = integer(cap_node), left = integer(cap_node), right = integer(cap_node),
               coef_start = integer(cap_node), coef_n = integer(cap_node), level_start = integer(cap_node), cut = double(cap_node),
               miss = double(cap_node), gain = double(cap_node), coef_var = integer(cap_coef), coef_val = double(cap_coef),
               level_bits = integer(cap_bits), inbag = integer(as.double(nb) * n), out_size = integer(3L),
               .what = "growing the forest", .seed = seed)
    nn <- seq_len(r$out_size[1L]); nc <- seq_len(r$out_size[2L]); nl <- seq_len(r$out_size[3L])
    c(list(tree_start = r$tree_start, inbag = r$inbag, size = r$out_size),
      lapply(r[c("var", "left", "right", "coef_start", "coef_n", "level_start", "cut", "miss", "gain")], function(v) v[nn]),
      list(coef_var = r$coef_var[nc], coef_val = r$coef_val[nc], level_bits = r$level_bits[nl]))
  }))
  # concatenation: the offsets of each block are shifted by the sizes of the blocks before it
  sizes <- vapply(parts, `[[`, integer(3L), "size")
  before <- function(i) c(0L, cumsum(sizes[i, ]))[seq_along(parts)]
  off_n <- before(1L); off_c <- before(2L); off_l <- before(3L)
  shift <- function(v, o) { i <- v >= 0L; v[i] <- v[i] + o; v }
  join <- function(name) unlist(lapply(parts, `[[`, name), use.names = FALSE)
  nz <- function(v, zero) if (length(v)) v else zero
  tr <- list(
    tree_start = c(unlist(lapply(seq_along(parts), function(k) parts[[k]]$tree_start[-length(parts[[k]]$tree_start)] + off_n[k])),
                   off_n[length(parts)] + sizes[1L, length(parts)]),
    var = join("var"), left = join("left"), right = join("right"),
    coef_start = unlist(lapply(seq_along(parts), function(k) shift(parts[[k]]$coef_start, off_c[k]))),
    coef_n = join("coef_n"),
    level_start = unlist(lapply(seq_along(parts), function(k) shift(parts[[k]]$level_start, off_l[k]))),
    cut = join("cut"), miss = join("miss"), gain = join("gain"),
    coef_var = nz(join("coef_var"), 0L), coef_val = nz(join("coef_val"), 0), level_bits = nz(join("level_bits"), 0L))
  list(trees = tr, inbag = join("inbag"))
}

# terminal nodes of the rows of X: m x ntree, row after row
.rf_apply <- function(tr, ntree, X, xtype, threads = 1L) {
  m <- nrow(X); p <- ncol(X)
  do.call(.rf_C, c(list("SX_rf_apply"), .rf_args(tr, ntree),
                   list(p, as.integer(xtype), m, .rm(X), as.integer(threads), leaf = integer(as.double(m) * ntree))))$leaf
}

# terminal-node estimates: matrix nodes x d (values of one node after another)
# the responses the trees were grown on: the scores of the classes for an ordinal forest
.rf_Yfit <- function(f) if (f@family == "ordinal") matrix(f@extra$ordinal$score[as.integer(f@Y[, 1L]) + 1L]) else f@Y

.rf_values <- function(f, estimand, grid = NULL, weight = NULL, horizon = 0, ncause = f@ncause, Y = .rf_Yfit(f), ytype = f@ytype,
                       leaf = f@leaf, inbag = f@inbag, honest = f@settings$honesty) {
  total <- length(f@trees$var)
  d <- switch(as.character(estimand), "0" = , "1" = length(grid), "2" = , "3" = length(grid) * ncause, "4" = 1L, "5" = ncause,
              sum(pmax(ytype, 1L)))
  og <- .rf_opt(grid, "double"); ow <- .rf_opt(weight, "double")
  r <- do.call(.rf_C, c(list("SX_rf_leaf_values", as.integer(estimand)), .rf_args(f@trees, f@ntree),
    list(nrow(Y), ncol(Y), .rm(Y), as.integer(ytype), leaf, inbag, as.integer(honest), length(grid), og[[1L]], og[[2L]],
         ow[[1L]], ow[[2L]], as.double(horizon), as.integer(ncause), f@settings$threads, value = double(as.double(total) * d))))
  list(value = r$value, d = as.integer(d))
}

# averages over the trees: out m x d; tree = TRUE also returns the values of every tree (ntree x m x d, last index fastest)
.rf_average <- function(f, v, leaf, m, oob = FALSE, tree = FALSE) {
  d <- v$d
  r <- do.call(.rf_C, c(list("SX_rf_average"), .rf_args(f@trees, f@ntree),
    list(d, v$value, as.integer(m), leaf, f@inbag, as.integer(oob), f@settings$threads, out = double(as.double(m) * d),
         as.integer(tree), tree_out = double(if (tree) as.double(f@ntree) * m * d else 1L))))
  out <- matrix(r$out, m, d, byrow = TRUE)
  out[is.nan(out)] <- NA_real_
  list(out = out, tree = if (tree) r$tree_out)
}

# estimates from the forest weights (quantiles, effects, pooled Kaplan-Meier)
.rf_weighted <- function(f, type, new_leaf, m, oob = FALSE, grid = NULL, Y = f@Y, tree = FALSE) {
  n <- nrow(Y)
  width <- switch(as.character(type), "0" = n, "1" = , "5" = length(grid), 1L)
  og <- .rf_opt(grid, "double")
  r <- do.call(.rf_C, c(list("SX_rf_weighted", as.integer(type)), .rf_args(f@trees, f@ntree),
    list(n, ncol(Y), .rm(Y), f@leaf, f@inbag, as.integer(f@settings$honesty), as.integer(m), new_leaf, as.integer(oob),
         length(grid), og[[1L]], og[[2L]], f@settings$threads, out = double(as.double(m) * width),
         as.integer(tree), tree_out = double(if (tree) as.double(f@ntree) * m else 1L))))
  out <- matrix(r$out, m, width, byrow = TRUE)
  out[is.nan(out)] <- NA_real_
  list(out = out, tree = if (tree) r$tree_out)
}

# variance of the forest estimate at m points from the tree values (tree after tree, m values each)
.rf_variance <- function(f, tree, m) {
  method <- switch(f@settings$variance, infjack = 0L, jackboot = 1L, littlebags = 2L)
  r <- .rf_C("SX_rf_variance", f@ntree, as.integer(m), f@n, tree, f@inbag, method, f@settings$bags,
             as.integer(f@settings$sample %in% c("subsample", "none")), f@settings$threads, var = double(m))
  r$var[is.nan(r$var)] <- NA_real_
  if (anyNA(r$var))
    warning(sum(is.na(r$var)), " of ", length(r$var), " standard errors are not available: the number of trees is too small to ",
            "separate the variance from the simulation error; grow more trees (ntree) or use little bags (bags = 20)", call. = FALSE)
  r$var
}

# ----------------------------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------------------------
# the covariate columns of a model frame as a numeric matrix with the types of the core
.rf_encode <- function(mf, labels, xlevels = NULL) {
  n <- nrow(mf); p <- length(labels)
  X <- matrix(NA_real_, n, p, dimnames = list(NULL, labels))
  xtype <- integer(p); lv <- list()
  for (j in seq_len(p)) {
    v <- mf[[labels[j]]]
    if (is.null(v)) stop("the covariate '", labels[j], "' is missing from the data", call. = FALSE)
    if (!is.null(dim(v))) stop("the covariate '", labels[j], "' is a matrix; give its columns as separate covariates", call. = FALSE)
    if (is.character(v)) v <- factor(v)
    known <- xlevels[[labels[j]]]
    if (!is.null(known)) {
      new <- setdiff(unique(as.character(v[!is.na(v)])), known$levels)
      if (length(new)) stop("new levels of ", labels[j], " that the forest has not seen: ", paste(new, collapse = ", "), call. = FALSE)
      v <- factor(as.character(v), levels = known$levels, ordered = known$ordered)
    }
    if (is.factor(v) && !is.null(xlevels) && is.null(known))
      stop("newdata: '", labels[j], "' was numeric when the forest was grown and is a factor or character in newdata", call. = FALSE)
    if (is.factor(v)) {
      lv[[labels[j]]] <- list(levels = levels(v), ordered = is.ordered(v))
      X[, j] <- as.integer(v) - 1L
      xtype[j] <- if (is.ordered(v)) 1L else if (nlevels(v) >= 2L) nlevels(v) else 0L
    } else if (is.numeric(v) || is.logical(v)) {
      if (!is.null(known)) stop(labels[j], " was a factor when the forest was grown", call. = FALSE)
      if (any(is.infinite(v))) stop(labels[j], " has infinite values", call. = FALSE)
      X[, j] <- as.double(v)
    } else stop("the covariate '", labels[j], "' must be numeric, logical, character or a factor", call. = FALSE)
  }
  list(X = X, xtype = xtype, xlevels = lv)
}

# response and covariates of a formula; the response decides the family
.rf_data <- function(formula, data) {
  if (!inherits(formula, "formula")) stop("formula must be a formula, for example Event(time, status) ~ x1 + x2", call. = FALSE)
  if (missing(data) || !is.data.frame(data)) stop("data must be a data frame", call. = FALSE)
  one_sided <- length(formula) == 2L
  lhs <- NULL; multi <- FALSE
  if (!one_sided) {
    lhs <- formula[[2L]]
    multi <- is.call(lhs) && is.name(lhs[[1L]]) && as.character(lhs[[1L]]) %in% c("cbind", "mixed")
  }
  rhs <- formula[c(1L, length(formula))]
  if (multi) rhs <- formula[c(1L, 3L)]
  rhs_one <- stats::as.formula(call("~", formula[[length(formula)]]), env = environment(formula))
  tt <- stats::terms(rhs_one, data = data[setdiff(names(data), all.vars(lhs))], specials = c("strata", "cluster", "tt", "frailty"))
  if (!is.null(attr(tt, "offset"))) .sx_no_offset(tt)
  if (any(!vapply(attr(tt, "specials"), is.null, logical(1))))
    stop("strata(), cluster(), tt() and frailty() are not used in forests: trees find interactions and time trends themselves; ",
         "give clusters with cluster = ", call. = FALSE)
  if (any(attr(tt, "order") > 1L)) stop("interaction terms are not needed in a forest: trees find interactions themselves", call. = FALSE)
  labels <- attr(tt, "term.labels")
  if (!length(labels)) stop("the formula has no covariates", call. = FALSE)
  mf <- stats::model.frame(tt, data = data, na.action = stats::na.pass)
  labels <- names(mf)
  y <- NULL; yn <- character(0)
  if (!one_sided) {
    env <- environment(formula)
    if (multi) {
      parts <- as.list(lhs)[-1L]
      y <- lapply(parts, eval, data, env)
      yn <- vapply(parts, function(e) paste(deparse(e), collapse = ""), "")
      if (!is.null(names(parts))) yn[nzchar(names(parts))] <- names(parts)[nzchar(names(parts))]
    } else {
      y <- eval(lhs, data, env)
      yn <- paste(deparse(lhs), collapse = "")
    }
  }
  list(mf = mf, labels = labels, y = y, ynames = yn, multi = multi, terms = tt, unsupervised = one_sided)
}

.rf_codes <- function(v, n, what) {
  if (is.null(v)) return(NULL)
  if (length(v) != n) stop(what, " must have one value per row of data (", n, ")", call. = FALSE)
  if (anyNA(v)) stop(what, " has missing values", call. = FALSE)
  match(v, unique(v)) - 1L
}

.rf_count <- function(x, what, min = 1L, null_ok = FALSE) {
  if (is.null(x) && null_ok) return(NULL)
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x > .sx_int_max || x != round(x))
    stop(what, " must be a whole number of at least ", min, if (is.numeric(x) && length(x) == 1L && isTRUE(x > .sx_int_max)) paste0(" and at most ", .sx_int_max), call. = FALSE)
  as.integer(x)
}

.rf_share <- function(x, what, lo = 0, hi = 1) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !(x > lo && x <= hi))
    stop(what, " must be a number in (", lo, ", ", hi, "]", call. = FALSE)
  as.double(x)
}

# the integer and double options of sc_rf_grow
.rf_options <- function(s, ncause, moment = 0L, probs = NULL) {
  ip <- as.integer(c(s$mtry, s$nodesize, s$minevent, s$nodedepth, s$nsplit,
                     match(s$sample, c("bootstrap", "subsample", "none", "balanced")) - 1L, s$honesty, s$bags,
                     s$splitmethod == "extratrees", if (s$splitmethod == "oblique") s$oblique else 0L, ncause, moment, length(probs)))
  dp <- as.double(c(s$sample_fraction, s$honesty_fraction, s$alpha, s$minprop, probs))
  if (!length(probs)) dp <- c(dp, 0)
  list(ip = ip, dp = dp)
}

# ----------------------------------------------------------------------------------------------
# rforest()
# ----------------------------------------------------------------------------------------------
#' Random forests for survival, competing risks and other outcomes
#'
#' @description
#' Grows a random forest. The response of the formula decides the kind of forest: \code{Event(time, status)} gives a
#' survival forest (status 0/1) or a competing-risks forest (status 0, 1, 2, ...); a number a regression forest; a
#' factor a classification forest; an ordered factor an ordinal forest; \code{cbind()} or \code{mixed()} of several
#' responses a multivariate forest; a formula without a response an unsupervised forest.
#'
#' \strong{Use it when} the form of the dependence on the covariates (non-linear effects, interactions, effects that
#' change with time) is not known and prediction matters more than a small number of interpretable coefficients.
#' Do not use it to test a treatment effect (see \code{\link{causal_forest}}) or to report a hazard ratio
#' (\code{\link{cox}}, \code{\link{fg}}).
#'
#' \strong{Use something else when} you want the effect of a treatment (\code{\link{causal_forest}},
#' \code{\link{adjusted_risk}}), a small model that can be written down (\code{\link{cox}}, \code{\link{fg}},
#' \code{\link{directcif}}, \code{\link{parsurv}}), or a description without covariates (\code{\link{km}},
#' \code{\link{aj}}).
#' @param formula response \code{~} covariates. Interactions need not be written; factors are split natively.
#' @param data a data frame.
#' @param ntree number of trees.
#' @param mtry number of covariates tried at every node; default \code{ceiling(sqrt(p))}, for regression and
#'   multivariate forests \code{ceiling(p/3)}.
#' @param nodesize smallest size of a terminal node; default 15 (survival, competing risks), 10 (probabilities of
#'   classes), 5 (regression) and 1 (classification with \code{sample = "bootstrap"}).
#' @param nodedepth largest depth of a tree; \code{NULL}: no limit.
#' @param splitrule split statistic. Survival: \code{"logrank"} (default), \code{"logrankscore"}, \code{"maxstat"},
#'   \code{"cindex"}, \code{"bs.gradient"}, \code{"conserve"}, \code{"ctree"}. Competing risks: \code{"gray"}
#'   (default), \code{"logrankcr"}. Regression: \code{"variance"} (default), \code{"maxstat"}, \code{"ctree"}.
#'   Classification: \code{"gini"} (default), \code{"hellinger"}, \code{"ctree"}. Several responses:
#'   \code{"covariance"} (default, numeric responses), \code{"variance"}, \code{"ctree"}.
#' @param splitmethod \code{"axis"}: splits on one covariate; \code{"extratrees"}: with cut points drawn uniformly
#'   (Geurts et al. 2006); \code{"oblique"}: on a linear combination of \code{oblique} of the \code{mtry} covariates
#'   drawn at a node (\code{mtry} is then at least 2). The coefficients are one Newton step of the Cox likelihood for
#'   survival outcomes (Jaeger et al. 2024) and the least squares fit of the node scores otherwise.
#' @param nsplit number of cut points tried per covariate, drawn at random; 0: all cut points.
#' @param oblique covariates per oblique split; default \code{min(mtry, p)}.
#' @param cause_weights weights of the causes in the composite split rule of a competing-risks forest; default equal.
#'   \code{c(1, 0)} splits for cause 1 alone.
#' @param sample \code{"subsample"} (default): \code{sample_fraction} of the rows without replacement;
#'   \code{"bootstrap"}: with replacement; \code{"none"}: every tree sees all rows (no out-of-bag predictions);
#'   \code{"balanced"} (classification): from every class as many rows as the rarest class has, with replacement
#'   (balanced random forest, as described by O'Brien and Ishwaran 2019). The class probabilities of such a forest are
#'   those of a population with classes of equal size, not of the data.
#' @param class_rule how a class is chosen. \code{"highest"} (default): classification, the most probable class; ordinal
#'   forest, the class in whose interval the average of the trees' scores lies. \code{"rfq"} (classification): the class with
#'   the largest ratio of its probability to its share in the data (O'Brien and Ishwaran 2019; with more than two classes
#'   an extension). \code{"vote"} (ordinal): every tree predicts a class and the most frequent one is taken, the
#'   prediction rule of Hornung (2020, sec. 2.2).
#' @param ordinal_performance weights of the classes in the criterion by which the scores of an ordinal forest are chosen
#'   (Hornung 2020, eqs. 2-3): \code{"proportional"} (default) to the class shares, aiming at few misclassified rows, or
#'   \code{"equal"}, giving rare classes the same weight.
#' @param sample_fraction rows drawn for every tree, as a share of all rows; \code{NULL}: 0.632 without replacement
#'   and 1 with replacement, the bootstrap sample of Breiman (2001). Without effect for \code{"none"} and \code{"balanced"}.
#' @param honesty \code{TRUE}: the rows of a tree are divided into a part that chooses the splits and a part that
#'   gives the estimates (Athey et al. 2019).
#' @param honesty_fraction share of the first part.
#' @param bags trees per group of the little bags variance (Athey et al. 2019); 1: standard errors by the
#'   infinitesimal jackknife (Wager et al. 2014), which needs many trees (of the order of the number of rows). A
#'   standard error that cannot be separated from the simulation error is \code{NA}, with a warning.
#' @param weights sampling weights of the rows.
#' @param cluster cluster of every row; whole clusters are drawn.
#' @param id subject of every row for time-varying covariates, with \code{Event(stop, status, entry = start)}. Whole
#'   subjects are drawn; \code{nodesize} counts rows, that is intervals.
#' @param na_action \code{"refuse"} (default): stop when a covariate is missing; \code{"impute"}: adaptive tree
#'   imputation (Ishwaran et al. 2008).
#' @param nimpute number of imputation rounds.
#' @param bs_prob for \code{splitrule = "bs.gradient"}: the share that fixes the time at which the Brier score is
#'   taken in a node, the last event time with survival above \code{1 - bs_prob} (randomForestSRC 3.10.0).
#' @param quantiles for \code{splitrule = "quantile"} of a regression forest: the levels the splits are chosen for
#'   (Athey et al. 2019).
#' @param alpha level of the tests of \code{"ctree"} and \code{"maxstat"}.
#' @param minprop smallest share of a daughter node in \code{"maxstat"}.
#' @param ntime number of points of the time grid of the survival curves; \code{NULL}: every event time.
#' @param pseudo_time survival and competing risks: one or more horizons; the forest is then a regression forest of the
#'   jackknife pseudo-values of the cumulative incidence (with one event type: of the risk) of \code{pseudo_cause} at these
#'   times (Mogensen and Gerds 2013). With several horizons every split serves all of them and \code{predict()} gives one
#'   column per horizon (an extension).
#' @param pseudo_cause cause of the pseudo-values.
#' @param threads number of threads, at most 1024; the results do not depend on it.
#' @param seed,rng random numbers: \code{rng = "R"} uses R's generator (set by \code{seed} when given),
#'   \code{rng = "core"} the generator of the core and needs a \code{seed}.
#' @details
#' Every tree is grown on a part of the rows (\code{sample}). In each node \code{mtry} covariates are drawn and the split
#' with the largest statistic of \code{splitrule} is taken (Breiman 2001; Ishwaran et al. 2008), until a daughter would
#' hold fewer than \code{nodesize} rows. The prediction for a subject is the average over the trees of the estimate in the
#' terminal node the subject reaches: the Nelson-Aalen and Kaplan-Meier estimates (survival), the Aalen-Johansen estimate of
#' the cumulative incidence of every cause (competing risks; Ishwaran et al. 2014), the mean or the class shares. An
#' \emph{out-of-bag} prediction of a training row uses only the trees that did not draw it, and behaves like a prediction of
#' new data.
#'
#' Split statistics: \code{"logrank"} (Ishwaran et al. 2008), \code{"logrankscore"}, \code{"maxstat"} (Wright et al. 2017),
#' \code{"cindex"} (Schmid et al. 2016), \code{"bs.gradient"} and \code{"conserve"} (as in randomForestSRC), \code{"gray"}
#' and \code{"logrankcr"} (Ishwaran et al. 2014), \code{"covariance"} (Segal and Xiao 2011), and \code{"ctree"}, the
#' permutation test of Hothorn et al. (2006) with a Bonferroni adjustment over the \code{mtry} covariates, which stops at
#' level \code{alpha} and does not prefer covariates with many cut points. With \code{Event(stop, status, entry = start)}
#' the risk sets respect the entry times (Fu and Simonoff 2017), and \code{id} gives time-varying covariates (Yao et al.
#' 2022).
#'
#' Ordinal forests (Hornung 2020): many sets of scores for the classes are tried with small regression forests, the sets
#' that predict the classes best are averaged, and the forest is grown on the resulting scores. A class is the interval in
#' which the average score of the trees lies, the rule by which the sets are compared; \code{class_rule = "vote"} takes the
#' class most trees predict, as the article does for new subjects. In simulations the average gave fewer misclassified rows
#' with balanced classes and a higher mean of the class rates with rare classes; the vote gave fewer misclassified rows
#' with very unbalanced classes.
#'
#' Standard errors: with \code{bags = 1} the infinitesimal jackknife with the correction for the finite number of trees
#' (Wager et al. 2014), for subsamples with the finite-sample factor of Wager and Athey (2018); with \code{bags > 1} the
#' little bags of Athey et al. (2019). They describe the simulation and sampling variability of the forest estimate, not its
#' bias.
#'
#' @section Interpreting the result:
#' The printed out-of-bag error is one minus Harrell's C for survival and competing risks (0.3 means that of 100 usable
#' pairs of subjects about 70 are ranked in the right order; 0.5 is chance), the mean squared error for numbers, and the
#' share of misclassified rows for classes. \code{predict(fit, newdata, times = 5)} giving 0.80 means an estimated
#' probability of 0.80 of no event up to time 5 for a subject with these covariates; with competing risks the cumulative
#' incidence 0.20 means an estimated probability of 0.20 that the event of that cause has happened by then. A prediction is
#' not a causal effect: changing a covariate of a subject need not change the outcome as the forest suggests.
#'
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring given the covariates}{the terminal-node estimates assume it. Compare predicted and
#'     observed risks with \code{plot(fit, "calibration")}.}
#'   \item{Rows are independent}{with several rows per subject or centre give \code{cluster}; whole clusters are drawn.}
#'   \item{Enough trees}{\code{plot(fit, "error")} must be flat at the right end; standard errors need many more trees than
#'     predictions.}
#'   \item{New subjects like the training subjects}{a forest does not extrapolate: outside the observed values the
#'     prediction stays at the value of the nearest region. \code{plot(fit, "partial")} shows the observed values.}
#' }
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{missing values in ...; remove those rows or use na_action = "impute"}}{the covariates named have missing
#'     values.}
#'   \item{\dQuote{the response must be Event(time, status), a number, a factor, or cbind() of several responses}}{for
#'     example \code{Surv()} on the left; use \code{Event()}.}
#'   \item{\dQuote{strata(), cluster(), tt() and frailty() are not used in forests}}{write the variable as a covariate; give
#'     clusters with \code{cluster = }.}
#'   \item{\dQuote{splitrule of a ... forest must be one of: ...}}{the rule belongs to another kind of response.}
#'   \item{\dQuote{splitmethod = "oblique" combines covariates linearly, so nominal factors ... cannot be used}}{code them
#'     as indicators or use \code{splitmethod = "axis"}.}
#'   \item{\dQuote{sample = "balanced" and class_rule = "rfq" both correct for the imbalance of the classes}}{use one.}
#'   \item{\dQuote{... standard errors are not available: the number of trees is too small ...}}{the simulation error is as
#'     large as the variance to be estimated: increase \code{ntree} or use \code{bags = 20}.}
#'   \item{\dQuote{sample = "none" gives no out-of-bag predictions; give newdata}}{every tree has seen every row.}
#' }
#'
#' @section Works with:
#' \code{predict()}, \code{print()}, \code{summary()}, \code{plot()}, \code{ggplot2::autoplot()}, \code{as.data.frame()},
#' \code{update()}, \code{formula()}, \code{nobs()}, \code{model.matrix()}, \code{residuals()} (regression);
#' \code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}, \code{\link{proximity}};
#' \code{\link{assess}}, \code{\link{cindex}}, \code{\link{roc_curve}} and \code{\link{adjusted_risk}} with
#' \code{method = "gformula"} for \code{Event()} responses; predicted risks can be given to \code{\link{risk_input}},
#' \code{\link{brier_score}} and \code{\link{decision_curve}}. Refused with a message: \code{coef()}, \code{vcov()},
#' \code{confint()}, \code{logLik()}, \code{AIC()}, \code{BIC()}, \code{anova()}, \code{simulate()} (a forest has no
#' parameters and no likelihood); \code{cif_data()}, \code{time_effects()}, \code{ph_test()} and \code{report()}.
#'
#' @section Validation:
#' Single trees on all rows give the same partition and terminal estimates as \code{randomForestSRC::rfsrc} and
#' \code{ranger::ranger} under equal rules (differences below 2e-15; ties and the conventions in which the packages differ
#' are listed in the register of oracles, section 108); with \code{splitrule = "ctree"} they equal
#' \code{partykit::ctree} (section 113), for survival when \code{ctree} is applied node by node. Accuracy against a known
#' truth is within the simulation error of the best of \code{randomForestSRC}, \code{ranger}, \code{aorsf}, \code{grf} and
#' \code{quantregForest}, or better (section 109). The root split with delayed entry maximises the score test of the
#' counting-process Cox model (20 of 20 data sets).
#'
#' @section Predictions:
#' \code{predict()} of a survival forest gives the survival probability; with \code{cause = 1} and no \code{type}, as for
#' a competing-risks forest, the cumulative incidence (the risk). Without \code{newdata} the predictions are out of bag.
#' \code{\link{cindex}(fit)} without \code{newdata} uses the out-of-bag risks too.
#' \code{assess()} predicts the rows of \code{data} with all trees, so its values for a forest on its training data are
#' apparent ones and much too good; give it out-of-bag risks, \code{risk_input(predict(fit, type = "risk", times = t),
#' times = t)}, or new data.
#' @section The figures:
#' \code{plot(fit, what = )} and \code{ggplot2::autoplot(fit, what = )} draw one of: \code{"error"} (default; the out-of-bag
#' error against the number of trees), \code{"importance"}, \code{"depth"} (minimal depth), \code{"map"} (distances between
#' the covariates in the trees), \code{"partial"} and \code{"surface"} (partial dependence on one and on two covariates),
#' \code{"curves"} (predicted curves of the rows \code{rows} or of \code{newdata}), \code{"calibration"}, \code{"groups"}
#' (observed curves in groups of the predicted risk), \code{"performance"} (Brier score over time), \code{"risk"} (predictions
#' of all rows), \code{"observed"} (regression), \code{"confusion"} (classes) and \code{"proximity"} (the rows in the order of
#' their out-of-bag predictions, of an unsupervised forest in the order of an average-linkage tree of the proximities). Arguments:
#' \code{variable}, \code{times}, \code{cause}, \code{newdata}, \code{rows}, \code{groups}, \code{level}; \code{hide} (names of
#' optional parts that are left out; a wrong name is answered by the list of the parts of the figure); \code{colors} (one
#' colour for a figure of one series, one for each series, or two or more colours between which a heat map runs);
#' \code{linetypes} and \code{linewidth}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXForest}. Its \code{summary()} reports the out-of-bag error; \code{predict()},
#'   \code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}} and \code{plot()} work on it.
#' @references
#' Athey S, Tibshirani J, Wager S (2019). Generalized random forests. Annals of Statistics 47:1148-1178.
#'
#' Breiman L (2001). Random forests. Machine Learning 45:5-32.
#'
#' Fu W, Simonoff JS (2017). Survival trees for left-truncated and right-censored data, with application to time-varying covariate data. Biostatistics 18:352-369.
#'
#' Geurts P, Ernst D, Wehenkel L (2006). Extremely randomized trees. Machine Learning 63:3-42.
#'
#' Hornung R (2020). Ordinal forests. Journal of Classification 37:4-17.
#'
#' Hothorn T, Hornik K, Zeileis A (2006). Unbiased recursive partitioning: a conditional inference framework. Journal of Computational and Graphical Statistics 15:651-674.
#'
#' Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.
#'
#' Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.
#'
#' Jaeger BC, Welden S, Lenoir K, Speiser JL, Segar MW, Pandey A, Pajewski NM (2024). Accelerated and interpretable oblique random survival forests. Journal of Computational and Graphical Statistics 33:192-207.
#'
#' Meinshausen N (2006). Quantile regression forests. Journal of Machine Learning Research 7:983-999.
#'
#' Mogensen UB, Gerds TA (2013). A random forest approach for competing risks based on pseudo-values. Statistics in Medicine 32:3102-3114.
#'
#' O'Brien R, Ishwaran H (2019). A random forests quantile classifier for class imbalanced data. Pattern Recognition 90:232-249.
#'
#' Schmid M, Wright MN, Ziegler A (2016). On the use of Harrell's C for clinical risk prediction via random survival forests. Expert Systems with Applications 63:450-459.
#'
#' Segal M, Xiao Y (2011). Multivariate random forests. WIREs Data Mining and Knowledge Discovery 1:80-87.
#'
#' Shi T, Horvath S (2006). Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics 15:118-138.
#'
#' Tang F, Ishwaran H (2017). Random forest missing data algorithms. Statistical Analysis and Data Mining 10:363-377.
#'
#' Wager S, Athey S (2018). Estimation and inference of heterogeneous treatment effects using random forests. Journal of the American Statistical Association 113:1228-1242.
#'
#' Wager S, Hastie T, Efron B (2014). Confidence intervals for random forests: the jackknife and the infinitesimal jackknife. Journal of Machine Learning Research 15:1625-1651.
#'
#' Wright MN, Dankowski T, Ziegler A (2017). Unbiased split variable selection for random survival forests using maximally selected rank statistics. Statistics in Medicine 36:1272-1284.
#'
#' Yao W, Frydman H, Larocque D, Simonoff JS (2022). Ensemble methods for survival function estimation with time-varying covariates. Statistical Methods in Medical Research 31:2217-2236.
#'
#' All references: \code{sx_references("rforest")}.
#' @seealso \code{\link{causal_forest}}, \code{\link{importance}}, \code{\link{partial_dependence}}, \code{\link{cox}},
#'   \code{\link{fg}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(150), x2 = runif(150))
#' t1 <- rexp(150, exp(d$x1))
#' cens <- runif(150, 0, 3)
#' d$time <- pmin(t1, cens)
#' d$status <- as.integer(t1 <= cens)
#' fit <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 100, seed = 1)
#' fit
#' plot(fit, "groups")
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
rforest <- function(formula, data, ntree = 500L, mtry = NULL, nodesize = NULL, nodedepth = NULL, splitrule = NULL,
                    splitmethod = c("axis", "extratrees", "oblique"), nsplit = 10L, oblique = NULL, cause_weights = NULL,
                    sample = c("subsample", "bootstrap", "none", "balanced"), class_rule = c("highest", "rfq", "vote"),
                    ordinal_performance = c("proportional", "equal"),
                    sample_fraction = NULL, honesty = FALSE,
                    honesty_fraction = 0.5, bags = 1L, weights = NULL, cluster = NULL, id = NULL,
                    na_action = c("refuse", "impute"), nimpute = 2L, bs_prob = 0.9, quantiles = c(0.1, 0.5, 0.9), alpha = 0.05, minprop = 0.1, ntime = 150L,
                    pseudo_time = NULL, pseudo_cause = 1L, threads = 1L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  splitmethod <- match.arg(splitmethod); sample <- match.arg(sample); na_action <- match.arg(na_action); rng <- match.arg(rng)
  class_rule <- match.arg(class_rule)
  ordinal_performance <- match.arg(ordinal_performance)
  seed <- .resolve_seed(seed, rng)
  ntree <- .rf_count(ntree, "ntree"); threads <- .rf_count(threads, "threads")
  d <- .rf_data(formula, data)
  if (length(formula) == 3L && is.data.frame(data)) formula <- .sx_undot(formula, data)
  cl$formula <- formula   # the formula itself, also when it was given as a variable: formula() and assess() read it from the call
  n0 <- nrow(d$mf)
  cluster_code <- .rf_codes(cluster, n0, "cluster"); id_code <- .rf_codes(id, n0, "id")
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != n0 || anyNA(weights) || any(weights < 0) || !any(weights > 0))
      stop("weights must be non-negative numbers, one per row, not all zero", call. = FALSE)
  }
  extra <- list(); time <- status <- NULL; ncause <- 1L; ylevels <- NULL

  # ---- response ----
  y <- d$y
  if (d$unsupervised) {
    family <- "unsupervised"
    keep <- rep(TRUE, n0)
  } else if (inherits(y, "SurvXInterval")) {
    stop("rforest() does not support interval-censored outcomes; use turnbull(), parsurv() or directcif()", call. = FALSE)
  } else if (inherits(y, "SurvXEvent")) {
    yy <- unclass(y)
    keep <- stats::complete.cases(yy)
    time <- as.double(yy[keep, 1L]); status <- as.integer(round(yy[keep, 2L]))
    entry <- if (ncol(yy) >= 3L) as.double(yy[keep, 3L])
    if (!any(status > 0L)) stop("no events", call. = FALSE)
    ncause <- max(status)
    family <- if (ncause > 1L) "competing" else "survival"
    Y <- cbind(time = time, status = status, entry = entry)
    ytype <- integer(ncol(Y))
  } else if (d$multi) {
    y <- lapply(y, function(v) if (is.character(v)) factor(v) else v)
    ok <- vapply(y, function(v) (is.numeric(v) || is.factor(v) || is.logical(v)) && is.null(dim(v)) && length(v) == n0, logical(1))
    if (length(y) < 2L || !all(ok)) stop("cbind() or mixed() on the left needs at least two numeric or factor responses", call. = FALSE)
    keep <- Reduce(`&`, lapply(y, function(v) !is.na(v)))
    family <- "multivariate"
    ylevels <- lapply(y, function(v) if (is.factor(v)) levels(v))
    ytype <- vapply(y, function(v) if (is.factor(v)) nlevels(v) else 0L, integer(1))
    Y <- do.call(cbind, lapply(y, function(v) if (is.factor(v)) as.integer(v[keep]) - 1L else as.double(v[keep])))
    colnames(Y) <- d$ynames
  } else {
    if (length(y) != n0 || !is.null(dim(y))) stop("the response must be one variable with a value for every row", call. = FALSE)
    if (is.character(y) || is.logical(y)) y <- factor(y)
    keep <- !is.na(y)
    if (is.factor(y)) {
      y <- droplevels(y[keep])
      if (nlevels(y) < 2L) stop("the response has fewer than two classes", call. = FALSE)
      family <- if (is.ordered(y) && nlevels(y) > 2L) "ordinal" else "classification"
      ylevels <- list(levels(y)); ytype <- nlevels(y)
      Y <- matrix(as.integer(y) - 1L, dimnames = list(NULL, d$ynames))
    } else if (is.numeric(y)) {
      family <- "regression"
      y <- as.double(y[keep])
      if (any(!is.finite(y))) stop("the response has infinite values", call. = FALSE)
      ytype <- 0L; Y <- matrix(y, dimnames = list(NULL, d$ynames))
    } else stop("the response must be Event(time, status), a number, a factor, or cbind() of several responses", call. = FALSE)
  }
  mf <- d$mf[keep, , drop = FALSE]
  if (!is.null(cluster_code)) cluster_code <- .rf_codes(cluster_code[keep], sum(keep), "cluster")
  if (!is.null(id_code)) id_code <- .rf_codes(id_code[keep], sum(keep), "id")
  if (!is.null(weights)) weights <- as.double(weights[keep])
  enc <- .rf_encode(mf, d$labels)
  X <- enc$X; xtype <- enc$xtype
  n <- nrow(X); p <- ncol(X)
  if (n < 10L) stop("a forest needs at least 10 rows", call. = FALSE)
  missing_x <- is.na(X)
  if (any(missing_x) && na_action == "refuse")
    stop("missing values in ", paste(colnames(X)[colSums(missing_x) > 0L], collapse = ", "),
         "; remove those rows or use na_action = \"impute\"", call. = FALSE)

  # ---- class imbalance ----
  if (family != "classification") {
    if (sample == "balanced") stop("sample = \"balanced\" draws the same number of rows of every class: it is for classification, not for a ",
                                   .rf_family_names[[family]], call. = FALSE)
    if (class_rule != "highest" && !(family == "ordinal" && class_rule == "vote"))
      stop("class_rule = \"", class_rule, "\" is not for a ", .rf_family_names[[family]],
           if (class_rule == "vote") ": it is for ordinal forests" else ": it is for classification", call. = FALSE)
  } else {
    if (class_rule == "vote")
      stop("class_rule = \"vote\" is for ordinal forests (an ordered factor with three or more levels)", call. = FALSE)
    if (sample == "balanced" && (!is.null(weights) || !is.null(cluster_code)))
      stop("sample = \"balanced\" does not take weights or cluster", call. = FALSE)
    if (sample == "balanced" && class_rule == "rfq")
      stop("sample = \"balanced\" and class_rule = \"rfq\" both correct for the imbalance of the classes; use one of them", call. = FALSE)
    if (class_rule == "rfq") extra$prior <- .sx_ew("div", as.double(tabulate(Y[, 1L] + 1L, ytype)), nrow(Y))
  }

  if (ordinal_performance != "proportional" && family != "ordinal")
    stop("ordinal_performance is for ordinal forests (an ordered factor with three or more levels)", call. = FALSE)

  # ---- pseudo-value forest ----
  if (!is.null(pseudo_time)) {
    if (!family %in% c("survival", "competing")) stop("pseudo_time needs an Event() response", call. = FALSE)
    if (!is.null(weights) || !is.null(id_code) || ncol(Y) > 2L)
      stop("pseudo_time: the pseudo-value forest does not take weights, id or delayed entry", call. = FALSE)
    pseudo_cause <- .rf_count(pseudo_cause, "pseudo_cause")
    if (pseudo_cause > ncause) stop("no event of cause ", pseudo_cause, call. = FALSE)
    if (!is.numeric(pseudo_time) || !length(pseudo_time) || anyNA(pseudo_time) || !all(pseudo_time > 0) || anyDuplicated(pseudo_time))
      stop("pseudo_time must be one or more distinct positive times", call. = FALSE)
    pseudo_time <- sort(as.double(pseudo_time))
    po <- .pseudo_obs_core(time, status, ncause, pseudo_cause, "cuminc", pseudo_time)
    pn <- if (length(pseudo_time) == 1L) "pseudo" else paste0("t = ", format(pseudo_time, trim = TRUE))
    Y <- matrix(po$theta, nrow(po$theta), dimnames = list(NULL, pn))
    ytype <- integer(length(pseudo_time)); family <- "pseudo"
    d$ynames <- pn
    extra$pseudo <- list(time = pseudo_time, cause = pseudo_cause)
  }

  # ---- unsupervised: real against synthetic rows ----
  if (family == "unsupervised") {
    if (any(missing_x)) stop("an unsupervised forest needs complete covariates", call. = FALSE)
    syn <- .with_seed(seed, .rf_C("SX_rf_synthetic", n, p, .rm(X), as.integer(xtype), 0L, seed = as.double(seed),
                                  out = double(as.double(n) * p), .seed = seed)$out)
    X_fit <- rbind(X, matrix(syn, n, p, byrow = TRUE))
    Y_fit <- matrix(rep(c(0L, 1L), each = n))
    ytype <- 2L; Y <- matrix(0L, n, 1L)
    if (!is.null(cluster_code) || !is.null(id_code) || !is.null(weights))
      stop("an unsupervised forest does not take weights, cluster or id", call. = FALSE)
  }

  # ---- settings ----
  if (!is.null(id_code) && !family %in% c("survival", "competing")) stop("id is used for time-varying covariates of an Event() response", call. = FALSE)
  kind <- switch(family, unsupervised = "classification", pseudo = if (ncol(Y) > 1L) "multivariate" else "regression",
                 ordinal = "regression", family)
  rules <- switch(kind, survival = c("logrank", "logrankscore", "maxstat", "cindex", "bs.gradient", "conserve", "ctree"),
                  competing = c("gray", "logrankcr"), regression = c("variance", "maxstat", "ctree", "quantile"),
                  classification = c("gini", "hellinger", "ctree"),
                  multivariate = c(if (all(ytype == 0L)) "covariance", "variance", "ctree"))
  if (is.null(splitrule)) splitrule <- rules[1L]
  if (!is.character(splitrule) || length(splitrule) != 1L || !splitrule %in% rules)
    stop("splitrule of a ", .rf_family_names[[family]], " must be one of: ", paste(rules, collapse = ", "), call. = FALSE)
  if (splitmethod == "oblique" && any(xtype >= 2L))
    stop("splitmethod = \"oblique\" combines covariates linearly, so nominal factors (", paste(colnames(X)[xtype >= 2L], collapse = ", "),
         ") cannot be used; code them as indicators or use splitmethod = \"axis\"", call. = FALSE)
  if (is.null(mtry)) {
    mtry <- if (family %in% c("regression", "multivariate", "pseudo")) .sx_ew("idiv", .sx_ew("add", p, 2), 3)
            else .sx_ew("ceiling", .sx_ew("sqrt", p))
    if (splitmethod == "oblique") mtry <- .sx_ew("pmax", mtry, .sx_ew("pmin", 2L, p))   # a combination needs two
  }
  mtry <- .rf_count(mtry, "mtry")
  if (mtry > p) stop("mtry cannot exceed the number of covariates (", p, ")", call. = FALSE)
  if (splitmethod == "oblique" && mtry < 2L)
    stop("splitmethod = \"oblique\" combines covariates, so mtry must be at least 2", call. = FALSE)
  if (is.null(nodesize))
    nodesize <- switch(family, survival = , competing = 15L, classification = if (sample %in% c("bootstrap", "balanced")) 1L else 10L,
                       unsupervised = 3L, 5L)
  oblique <- .rf_count(oblique, "oblique", 2L, null_ok = TRUE) %||% max(2L, min(mtry, p))
  if (splitmethod == "oblique" && p < 2L) stop("an oblique split needs at least two covariates", call. = FALSE)
  bags <- .rf_count(bags, "bags")
  if (bags > 1L && ntree %% bags != 0L) stop("ntree must be a multiple of bags", call. = FALSE)
  if (!is.logical(honesty) || length(honesty) != 1L || is.na(honesty)) stop("honesty must be TRUE or FALSE", call. = FALSE)
  ntime <- .rf_count(ntime, "ntime", 2L, null_ok = TRUE)
  cause_w <- NULL
  if (family == "competing") {
    if (!is.null(cause_weights)) {
      if (!is.numeric(cause_weights) || length(cause_weights) != ncause || anyNA(cause_weights) || any(cause_weights < 0) ||
          !any(cause_weights > 0))
        stop("cause_weights must be ", ncause, " non-negative numbers, one per cause, not all zero", call. = FALSE)
      cause_w <- as.double(cause_weights)
    } else cause_w <- rep(1, ncause)
  } else if (!is.null(cause_weights)) stop("cause_weights is for competing risks", call. = FALSE)
  s <- list(ntree = ntree, mtry = mtry, nodesize = .rf_count(nodesize, "nodesize"), minevent = 0L,
            nodedepth = .rf_count(nodedepth, "nodedepth", null_ok = TRUE) %||% -1L, nsplit = .rf_count(nsplit, "nsplit", 0L),
            splitmethod = splitmethod, oblique = oblique, sample = sample,
            sample_fraction = .rf_share(if (is.null(sample_fraction)) if (sample == "bootstrap") 1 else 0.632 else sample_fraction, "sample_fraction"), honesty = honesty,
            honesty_fraction = .rf_share(honesty_fraction, "honesty_fraction"), bags = bags, alpha = .rf_share(alpha, "alpha"),
            minprop = .rf_share(minprop, "minprop", 0, 0.5), threads = threads, seed = seed, rng = rng, na_action = na_action,
            variance = if (bags > 1L) "littlebags" else "infjack", class_rule = class_rule, ordinal_performance = ordinal_performance)
  fam_code <- .rf_family_codes[[kind]]
  probs <- NULL
  if (splitrule == "bs.gradient") probs <- .rf_share(bs_prob, "bs_prob")
  if (splitrule == "quantile") {
    if (!is.numeric(quantiles) || !length(quantiles) || anyNA(quantiles) || any(quantiles <= 0 | quantiles >= 1))
      stop("quantiles must lie between 0 and 1", call. = FALSE)
    probs <- sort(as.double(quantiles)); fam_code <- .rf_family_codes[["moment"]]
  }
  s$probs <- probs
  s$cause_weights <- cause_w                       # the refits of importance() split by the same rule
  o <- .rf_options(s, ncause, probs = probs)

  # ---- ordinal forest: the class borders are chosen first (Hornung 2020) ----
  if (family == "ordinal") {
    J <- ytype
    ord <- .rf_ordinal(X, xtype, as.integer(Y[, 1L]), J, o, cluster_code, weights, threads, seed, equal = ordinal_performance == "equal")
    extra$ordinal <- ord
    Y_fit <- matrix(ord$score[as.integer(Y[, 1L]) + 1L])
    X_fit <- X
    ytype_fit <- 0L
  } else if (family != "unsupervised") {
    X_fit <- X; Y_fit <- Y; ytype_fit <- ytype
  } else ytype_fit <- 2L

  grow <- function(X_fit) .rf_grow(fam_code, .rf_rules[[splitrule]], X_fit, xtype, Y_fit, ytype_fit, ntree, o$ip, o$dp,
                                   id_code, cluster_code, weights, cause_w, threads, seed)
  g <- grow(X_fit)
  leaf <- .rf_apply(g$trees, ntree, X_fit, xtype, threads)

  # ---- imputation: the cells filled by one forest are used to grow the next (Ishwaran et al. 2008, sec. 8) ----
  if (any(missing_x) && family != "unsupervised") {
    miss <- as.integer(t(missing_x))
    Xi <- X_fit
    for (k in seq_len(.rf_count(nimpute, "nimpute"))) {
      imp <- do.call(.rf_C, c(list("SX_rf_impute"), .rf_args(g$trees, ntree),
        list(n, p, .rm(X_fit), as.integer(xtype), miss, leaf, g$inbag, as.integer(honesty), threads, out = double(as.double(n) * p))))
      Xi <- matrix(imp$out, n, p, byrow = TRUE, dimnames = dimnames(X))
      g <- grow(Xi)
      leaf <- .rf_apply(g$trees, ntree, Xi, xtype, threads)
    }
    extra$imputed <- Xi
    extra$missing <- missing_x
    X_fit <- Xi
  }

  # training grid of the survival curves
  grid <- utimes <- ucount <- numeric(0)
  if (family %in% c("survival", "competing")) {
    utimes <- sort(unique(time)); ucount <- as.double(tabulate(match(time, utimes), length(utimes)))
    ev <- sort(unique(time[status > 0L]))
    grid <- if (is.null(ntime) || length(ev) <= ntime) ev
            else unique(.sx_quantile(ev, .sx_ew("div", seq_len(ntime), ntime), type = 1L))
  }
  if (family == "unsupervised") {
    extra$train_X <- X_fit; extra$synthetic_Y <- Y_fit
  }
  f <- SurvXForest(model_call = cl, terms = d$terms, family = family, splitrule = splitrule, X = X, xtype = xtype,
                   xlevels = enc$xlevels, Y = if (family == "unsupervised") Y_fit else Y, ytype = as.integer(ytype_fit), ylevels = ylevels,
                   ynames = if (length(d$ynames)) d$ynames else "", time = time, status = status, weights = weights,
                   cluster = cluster_code, id = id_code, n = as.integer(if (family == "unsupervised") 2L * n else n),
                   ncause = as.integer(ncause), trees = g$trees, ntree = ntree, inbag = g$inbag, leaf = leaf, grid = grid,
                   utimes = utimes, ucount = ucount, settings = s, oob = NULL, error = NULL, extra = extra)
  .rf_finish(f)
}

# score sets of an ordinal forest: the sets whose small forests predict the classes best are averaged
.rf_ordinal <- function(X, xtype, y, J, o, cluster, weights, threads, seed, nset = 100L, nperm = 100L, ntree_set = 30L, nbest = 10L,
                        equal = FALSE) {
  r <- .with_seed(seed, .rf_C("SX_rf_ordinal_sets", J, nset, nperm, seed = as.double(seed), border = double(nset * (J + 1L)),
                              score = double(nset * J), .seed = seed))
  border <- matrix(r$border, nset, J + 1L, byrow = TRUE); score <- matrix(r$score, nset, J, byrow = TRUE)
  # class weights of the performance function (Hornung 2020, eqs. 2-3): equal, or the shares of the classes
  cw <- .sx_ew("div", as.double(if (equal) rep(1L, J) else tabulate(y + 1L, J)), if (equal) J else length(y))
  perf <- double(nset)
  n <- nrow(X)
  for (k in seq_len(nset)) {
    Yk <- matrix(score[k, y + 1L])
    s_k <- .seed_plus(seed, k)
    g <- .rf_grow(.rf_family_codes[["regression"]], .rf_rules[["variance"]], X, xtype, Yk, 0L, ntree_set, o$ip, o$dp,
                  NULL, cluster, weights, NULL, threads, s_k)
    leaf <- .rf_apply(g$trees, ntree_set, X, xtype, threads)
    probe <- SurvXForest(model_call = NULL, terms = NULL, family = "regression", splitrule = "variance", X = X, xtype = xtype,
                         xlevels = list(), Y = Yk, ytype = 0L, ylevels = NULL, ynames = "", time = NULL, status = NULL,
                         weights = NULL, cluster = NULL, id = NULL, n = as.integer(n), ncause = 1L, trees = g$trees,
                         ntree = as.integer(ntree_set), inbag = g$inbag, leaf = leaf, grid = numeric(0), utimes = numeric(0),
                         ucount = numeric(0), settings = list(honesty = FALSE, threads = threads), oob = NULL, error = NULL, extra = list())
    z <- .rf_average(probe, .rf_values(probe, 6L), leaf, n, oob = TRUE)$out[, 1L]
    hat <- .rf_C("SX_rf_ordinal_class", n, J, as.double(z), as.double(border[k, ]), out = integer(n))$out
    use <- hat >= 0L
    perf[k] <- .rf_C("SX_rf_ordinal_performance", sum(use), J, as.integer(y[use]), hat[use], 1L, cw, out = double(1))$out
  }
  best <- order(perf, decreasing = TRUE)[seq_len(min(nbest, nset))]
  b <- .sx_colmeans(border[best, , drop = FALSE])
  mid <- .sx_ew("mul", .sx_ew("add", b[-length(b)], b[-1L]), 0.5)
  list(border = as.double(b), score = .sx_qnorm(mid), performance = perf)
}

# out-of-bag predictions and error of a new forest
.rf_finish <- function(f) {
  if (f@family == "unsupervised") return(f)
  est <- .rf_main(f)
  o <- .rf_average(f, est, f@leaf, f@n, oob = TRUE)$out
  f@oob <- o
  f@error <- .rf_error_value(f, o)
  if (f@family == "ordinal") {                    # also the share of rows whose class is missed
    hat <- as.integer(.rf_predict(f, type = "class")) - 1L
    ok <- !is.na(hat)
    f@error <- c(f@error, misclassification = .sx_reduce("mean", as.double(.sx_cmp("ne", hat[ok], f@Y[ok, 1L]))))
  }
  f
}

# the quantity whose out-of-bag error and importance are reported: mortality (survival), years lost to each cause
# (competing risks), the response or the class probabilities
.rf_main <- function(f) {
  switch(f@family,
         survival = .rf_values(f, 4L, grid = f@utimes, weight = f@ucount),
         competing = .rf_values(f, 5L, horizon = .sx_reduce("max", f@time)),
         .rf_values(f, 6L))
}

# error measures of every outcome: rows (measure, prediction column, response column, classes, cause), 0-based columns
# "report": the errors kept with a forest; "default": the error of the importance. With imbalanced classes (class_rule "rfq"
# or balanced sampling) the geometric mean of the class rates replaces the misclassification (O'Brien and Ishwaran 2019).
.rf_imbalanced <- function(f) f@family == "classification" && (identical(f@settings$class_rule, "rfq") || identical(f@settings$sample, "balanced"))
.rf_specs <- function(f, measure = c("default", "brier", "gmean", "report")) {
  measure <- match.arg(measure)
  if (measure == "report")
    return(c(.rf_specs_one(f, "misclass"), if (.rf_imbalanced(f)) .rf_specs_one(f, "gmean")))
  .rf_specs_one(f, if (measure == "default") if (.rf_imbalanced(f)) "gmean" else "misclass" else measure)
}
.rf_specs_one <- function(f, measure) {
  one <- function(m, col, ycol = 0L, nclass = 0L, cause = 0L, label) list(spec = as.integer(c(m, col, ycol, nclass, cause)), label = label)
  fam <- f@family
  if (fam == "survival") return(list(one(3L, 0L, cause = 1L, label = "1 - C")))
  if (fam == "competing") return(lapply(seq_len(f@ncause), function(k) one(3L, k - 1L, cause = k, label = paste0("1 - C, cause ", k))))
  if (fam %in% c("regression", "ordinal") || (fam == "pseudo" && length(f@ytype) == 1L))
    return(list(one(0L, 0L, label = "mean squared error")))
  out <- list(); col <- 0L
  for (j in seq_along(f@ytype)) {
    k <- f@ytype[j]
    nm <- if (length(f@ytype) > 1L) paste0(", ", f@ynames[j]) else ""
    if (k >= 2L) {
      m <- switch(measure, misclass = 2L, brier = 1L, gmean = 4L)
      out[[length(out) + 1L]] <- one(m, col, j - 1L, k, label = paste0(c("Brier score", "misclassification", "", "1 - G-mean")[m], nm))
      col <- col + k
    } else {
      out[[length(out) + 1L]] <- one(0L, col, j - 1L, label = paste0("mean squared error", nm))
      col <- col + 1L
    }
  }
  out
}

# class_rule "rfq" classifies by the largest ratio of the class probability to the share of the class (for two classes: the
# rarer class when its probability is at least its share, O'Brien and Ishwaran 2019); the errors of the classes are therefore
# taken from these ratios. d: values per node or row, x stored one node (or row) after another.
.rf_decide <- function(f, x) {
  if (!identical(f@settings$class_rule, "rfq")) return(x)
  .sx_ew("div", x, rep(f@extra$prior, length.out = length(x)))
}

.rf_error_value <- function(f, pred, measure = "report") {
  specs <- .rf_specs(f, measure)
  pred_m <- if (measure != "brier" && f@family == "classification") t(matrix(.rf_decide(f, as.double(t(pred))), ncol(pred))) else pred
  pred_m[is.na(pred_m)] <- NaN
  v <- vapply(specs, function(s) {
    r <- .rf_C("SX_rf_error", nrow(pred_m), ncol(pred_m), .rm(pred_m), ncol(f@Y), .rm(.rf_Yfit(f)), s$spec[1L], s$spec[2L], s$spec[3L],
               s$spec[4L], s$spec[5L], out = double(1))
    r$out
  }, numeric(1))
  v[is.nan(v)] <- NA_real_
  stats::setNames(v, vapply(specs, `[[`, "", "label"))
}

# error of the out-of-bag ensemble against the number of trees
.rf_error_path <- function(f, nstep = 50L) {
  v <- .rf_main(f)
  if (f@family == "classification") v$value <- .rf_decide(f, v$value)
  tree <- .rf_average(f, v, f@leaf, f@n, oob = TRUE, tree = TRUE)$tree
  block <- max(1L, f@ntree %/% nstep)
  nstep <- f@ntree %/% block
  specs <- .rf_specs(f, "report")
  out <- vapply(specs, function(s) {
    .rf_C("SX_rf_error_path", f@ntree, f@n, v$d, tree, f@inbag, s$spec[1L], ncol(f@Y), .rm(.rf_Yfit(f)), s$spec[2L], s$spec[3L],
          s$spec[4L], s$spec[5L], block, nstep, out = double(nstep))$out
  }, numeric(nstep))
  out <- matrix(out, nstep, length(specs), dimnames = list(NULL, vapply(specs, `[[`, "", "label")))
  out[is.nan(out)] <- NA_real_
  list(ntree = seq_len(nstep) * block, error = out)
}

# ----------------------------------------------------------------------------------------------
# prediction
# ----------------------------------------------------------------------------------------------
# covariates of new data, coded as at growing
.rf_newX <- function(f, newdata) {
  if (!is.data.frame(newdata)) stop("newdata must be a data frame", call. = FALSE)
  tt <- f@terms
  miss <- setdiff(all.vars(tt), names(newdata))
  if (length(miss)) stop("newdata does not have the variables of the forest: ", paste(miss, collapse = ", "), call. = FALSE)
  mf <- stats::model.frame(tt, data = newdata, na.action = stats::na.pass)
  .rf_encode(mf, colnames(f@X), f@xlevels)$X
}

.rf_types <- list(survival = c("survival", "chf", "risk", "mortality", "years_lost", "pooled", "leaf"),
                  competing = c("cif", "cschf", "survival", "years_lost", "leaf"),
                  regression = c("response", "quantile", "weights", "leaf"),
                  classification = c("prob", "class", "leaf"), ordinal = c("class", "score", "leaf"),
                  multivariate = c("response", "leaf"), unsupervised = "leaf", pseudo = c("response", "leaf"))

.rf_limits <- function(est, var, level, lo = NULL, hi = NULL) {
  z <- .zq(level)
  se <- .sx_ew("sqrt", var)
  lower <- .sx_ew("sub", est, .sx_ew("mul", se, z)); upper <- .sx_ew("add", est, .sx_ew("mul", se, z))
  if (!is.null(lo)) lower <- .sx_ew("pmax", lower, lo)
  if (!is.null(hi)) upper <- .sx_ew("pmin", upper, hi)
  list(se = se, lower = lower, upper = upper)
}

# estimates of the columns of a terminal value with their limits: matrices m x d
.rf_columns <- function(f, v, leaf, m, oob, se.fit, level, lo = NULL, hi = NULL) {
  r <- .rf_average(f, v, leaf, m, oob = oob, tree = se.fit)
  if (!se.fit) return(r$out)
  d <- v$d
  tree <- array(r$tree, c(d, m, f@ntree))
  var <- matrix(NA_real_, m, d)
  for (j in seq_len(d)) var[, j] <- .rf_variance(f, as.double(tree[j, , ]), m)
  c(list(fit = r$out), .rf_limits(r$out, var, level, lo, hi))
}

# predict() of a forest
.rf_predict <- function(object, newdata = NULL, type = NULL, times = NULL, cause = NULL, probs = c(0.1, 0.5, 0.9),
                        se.fit = FALSE, level = 0.95, ...) {
  f <- object
  types <- .rf_types[[f@family]]
  # naming a cause asks for its cumulative incidence; with one event type that is the risk, 1 - survival (the form in which
  # the evaluators of the package ask every model for predictions)
  if (is.null(type) && f@family == "survival" && !is.null(cause)) {
    if (length(cause) != 1L || cause != 1) stop("the forest has one event type: cause must be 1", call. = FALSE)
    type <- "risk"
  }
  if (is.null(type)) type <- types[1L]
  if (!is.character(type) || length(type) != 1L || !type %in% types)
    stop("type of a ", .rf_family_names[[f@family]], " must be one of: ", paste(types, collapse = ", "), call. = FALSE)
  if (!is.logical(se.fit) || length(se.fit) != 1L || is.na(se.fit)) stop("se.fit must be TRUE or FALSE", call. = FALSE)
  if (se.fit && !type %in% c("survival", "chf", "risk", "cif", "cschf", "response", "prob"))
    stop("standard errors are not available for type = \"", type, "\"", call. = FALSE)
  if (se.fit && f@ntree < 50L) stop("standard errors need at least 50 trees", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  oob <- is.null(newdata)
  if (oob) {
    if (f@settings$sample == "none" && type != "leaf") stop("sample = \"none\" gives no out-of-bag predictions; give newdata", call. = FALSE)
    leaf <- f@leaf; m <- f@n
  } else {
    X <- .rf_newX(f, newdata); m <- nrow(X)
    leaf <- .rf_apply(f@trees, f@ntree, X, f@xtype, f@settings$threads)
  }
  if (type == "leaf") return(matrix(leaf, m, f@ntree, byrow = TRUE))
  surv <- f@family %in% c("survival", "competing")
  if (surv && type %in% c("survival", "chf", "risk", "cif", "cschf", "pooled")) {
    if (is.null(times)) times <- f@grid
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(times < 0)) stop("times must be non-negative numbers", call. = FALSE)
    grid <- sort(unique(as.double(times))); at <- match(times, grid)
  }
  tn <- if (surv && !is.null(times)) format(times, trim = TRUE)
  take <- function(r, cols, names) {
    pick <- function(M) { M <- M[, cols, drop = FALSE]; colnames(M) <- names; M }
    if (se.fit) lapply(r, pick) else pick(r)
  }
  if (f@family == "survival") {
    if (type == "mortality") return(.rf_average(f, .rf_values(f, 4L, grid = f@utimes, weight = f@ucount), leaf, m, oob)$out[, 1L])
    if (type == "years_lost") {
      h <- .rf_horizon(f, times)
      return(.rf_average(f, .rf_values(f, 5L, horizon = h), leaf, m, oob)$out[, 1L])
    }
    if (type == "pooled") {
      out <- .rf_weighted(f, 5L, leaf, m, oob, grid = grid)$out[, at, drop = FALSE]
      colnames(out) <- tn
      return(out)
    }
    v <- .rf_values(f, if (type == "chf") 0L else 1L, grid = grid)
    r <- .rf_columns(f, v, leaf, m, oob, se.fit, level, lo = 0, hi = if (type == "chf") NULL else 1)
    r <- take(r, at, tn)
    if (type == "risk") {
      if (!se.fit) return(.sx_ew("complement", r))
      return(list(fit = .sx_ew("complement", r$fit), se = r$se, lower = .sx_ew("complement", r$upper), upper = .sx_ew("complement", r$lower)))
    }
    return(r)
  }
  if (f@family == "competing") {
    K <- f@ncause
    if (!is.null(cause)) {
      cause <- .rf_count(cause, "cause")
      if (cause > K) stop("cause must be between 1 and ", K, call. = FALSE)
    }
    if (type == "years_lost") {
      h <- .rf_horizon(f, times)
      out <- .rf_average(f, .rf_values(f, 5L, horizon = h), leaf, m, oob)$out
      colnames(out) <- paste0("cause.", seq_len(K))
      return(if (is.null(cause)) out else out[, cause])
    }
    if (type == "survival") {
      r <- .rf_columns(f, .rf_values(f, 1L, grid = grid), leaf, m, oob, FALSE, level)
      return(take(r, at, tn))
    }
    v <- .rf_values(f, if (type == "cif") 2L else 3L, grid = grid)
    ng <- length(grid)
    one <- function(k) {
      j <- (k - 1L) * ng + at
      vk <- if (se.fit) {
        sub <- matrix(v$value, ncol = v$d, byrow = TRUE)[, j, drop = FALSE]
        list(value = .rm(sub), d = length(j))
      } else v
      r <- .rf_columns(f, vk, leaf, m, oob, se.fit, level, lo = 0, hi = if (type == "cif") 1 else NULL)
      take(r, if (se.fit) seq_along(j) else j, tn)
    }
    if (!is.null(cause)) return(one(cause))
    if (se.fit) return(stats::setNames(lapply(seq_len(K), one), paste0("cause.", seq_len(K))))
    all <- .rf_average(f, v, leaf, m, oob)$out
    out <- array(NA_real_, c(m, length(at), K), list(NULL, tn, paste0("cause.", seq_len(K))))
    for (k in seq_len(K)) out[, , k] <- all[, (k - 1L) * ng + at]
    return(out)
  }
  if (f@family %in% c("regression", "pseudo")) {
    if (type == "weights") return(.rf_weighted(f, 0L, leaf, m, oob)$out)
    if (type == "quantile") {
      if (!is.numeric(probs) || !length(probs) || anyNA(probs) || any(probs <= 0 | probs >= 1)) stop("probs must lie between 0 and 1", call. = FALSE)
      out <- .rf_weighted(f, 1L, leaf, m, oob, grid = as.double(probs))$out
      colnames(out) <- paste0("q", format(probs, trim = TRUE))
      return(out)
    }
    r <- .rf_columns(f, .rf_values(f, 6L), leaf, m, oob, se.fit, level)
    if (length(f@ytype) > 1L) {        # pseudo-values at several horizons
      name <- function(M) { colnames(M) <- f@ynames; M }
      return(if (se.fit) lapply(r, name) else name(r))
    }
    return(if (se.fit) lapply(r, function(M) M[, 1L]) else r[, 1L])
  }
  if (f@family == "ordinal") {
    J <- length(f@ylevels[[1L]]); vote <- type == "class" && identical(f@settings$class_rule, "vote")
    a <- .rf_average(f, .rf_values(f, 6L), leaf, m, oob, tree = vote)
    z <- a$out[, 1L]
    if (type == "score") return(z)
    if (vote) {                                  # the class most trees predict (Hornung 2020, sec. 2.2)
      k <- .rf_C("SX_rf_ordinal_vote", f@ntree, m, J, a$tree, f@inbag, as.integer(oob), f@extra$ordinal$border, out = integer(m))$out
    } else {
      zz <- z; zz[is.na(zz)] <- NaN
      k <- .rf_C("SX_rf_ordinal_class", m, J, zz, f@extra$ordinal$border, out = integer(m))$out
    }
    k[k < 0L] <- NA_integer_
    return(factor(f@ylevels[[1L]][k + 1L], levels = f@ylevels[[1L]], ordered = TRUE))
  }
  if (f@family == "classification") {
    lv <- f@ylevels[[1L]]
    r <- .rf_columns(f, .rf_values(f, 6L), leaf, m, oob, se.fit && type == "prob", level, lo = 0, hi = 1)
    name <- function(M) { colnames(M) <- lv; M }
    if (type == "prob") return(if (se.fit) lapply(r, name) else name(r))
    pr <- r; pr[is.na(pr)] <- NaN
    prior <- .rf_opt(f@extra$prior, "double")
    k <- .rf_C("SX_rf_classify", m, length(lv), .rm(pr), prior[[1L]], prior[[2L]], out = integer(m))$out
    k[k < 0L] <- NA_integer_
    return(factor(lv[k + 1L], levels = lv))
  }
  # multivariate
  out <- .rf_average(f, .rf_values(f, 6L), leaf, m, oob)$out
  colnames(out) <- unlist(lapply(seq_along(f@ytype), function(j)
    if (f@ytype[j] >= 2L) paste0(f@ynames[j], ":", f@ylevels[[j]]) else f@ynames[j]))
  out
}

# the horizon of the years lost: one time, by default the largest observed time
.rf_horizon <- function(f, times) {
  if (is.null(times)) return(.sx_reduce("max", f@time))
  if (!is.numeric(times) || length(times) != 1L || !(times > 0)) stop("times must be one horizon for years lost", call. = FALSE)
  as.double(times)
}
