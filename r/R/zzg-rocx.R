# Further ROC analyses (ADR-018; docs/R8C_ROC_DESIGN.md, section 14): comparisons by permutation, further cut-offs, two
# analyses, more than two classes and power. All numbers come from the core.

# the empirical sensitivity and specificity of the marker at a threshold (positive: x >= cut)
.roc_at_cut <- function(y, x, w, cut) {
  w <- if (is.null(w)) rep(1, length(y)) else w
  above <- .sx_cmp("ge", x, cut)
  c(.sx_ew("div", .sx_reduce("sum", .sx_ew("mul", w, as.double(above & y == 1L))), .sx_reduce("sum", w[y == 1L])),
    .sx_ew("div", .sx_reduce("sum", .sx_ew("mul", w, as.double(!above & y == 0L))), .sx_reduce("sum", w[y == 0L])))
}

# predictive values of a point from sensitivity, specificity and prevalence (Bayes), computed by the core
.roc_predictive <- function(sens, spec, p) {
  q <- .sx_ew("complement", p)
  a <- .sx_ew("mul", sens, p); b <- .sx_ew("mul", .sx_ew("complement", spec), q)
  c0 <- .sx_ew("mul", spec, q); d <- .sx_ew("mul", .sx_ew("complement", sens), p)
  c(.sx_ew("div", a, .sx_ew("add", a, b)), .sx_ew("div", c0, .sx_ew("add", c0, d)))
}

# the cut-offs that are not points chosen on the empirical curve, and the corrected p-value of the minimum p-value criterion
.roc_extra_cutoffs <- function(x, y, xm, prevalence, opt) {
  labs <- x@labels
  models <- intersect(opt$cutoff, .roc_model_criteria)
  if (length(models)) {
    rows <- do.call(rbind, lapply(seq_along(labs), function(s) do.call(rbind, lapply(models, function(cr) {
      cut <- sens <- spec <- NA_real_
      if (cr != "youden_bagged") {
        r <- .C("SX_roc_cutpoint", length(y), as.integer(y), as.double(xm[, s]), match(cr, c("youden_normal", "youden_boxcox", "youden_kernel")) - 1L,
                out = double(8L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
        if (r$rc != 0L) stop("cutoff = \"", cr, "\", ", labs[s], ": ",
                             switch(as.character(r$rc), "-2" = "the Box-Cox transformation needs a positive marker", "-4" = "the mean of the marker is not larger among the cases",
                                    "-5" = "a kernel estimate needs at least two different values among the cases and among the controls", paste("internal error code", r$rc)), call. = FALSE)
        cut <- r$out[1L]; sens <- r$out[3L]; spec <- r$out[4L]
      }
      pv <- if (is.na(sens)) c(NA_real_, NA_real_) else .roc_predictive(sens, spec, prevalence)
      .df(list(source = labs[s], time = NA_real_, criterion = cr, threshold = cut, sensitivity = sens, specificity = spec, ppv = pv[1L], npv = pv[2L]))
    }))))
    k <- if (is.null(x@cutoffs)) rows else {
      old <- x@cutoffs
      for (v in setdiff(names(old), names(rows))) rows[[v]] <- NA_real_
      rbind(old, rows[names(old)])
    }
    rownames(k) <- NULL
    x@cutoffs <- k
    if (any(models != "youden_bagged"))
      x@notes <- c(x@notes, "model-based cut-offs: sensitivity and specificity are those of the fitted distributions, not the proportions observed at the threshold (Fluss et al. 2005)")
  }
  if ("min_p" %in% opt$cutoff) {
    k <- x@cutoffs
    k$p_adjusted <- NA_real_
    counts <- c(sum(y == 1L), sum(y == 0L))
    for (s in seq_along(labs)) {
      cv <- x@curves[x@curves$source == labs[s], , drop = FALSE]
      m <- .roc_pick(cv$sensitivity, cv$specificity, "min_p", prevalence, opt$cost, NULL, counts, opt$eps, value = TRUE)
      if (is.na(m$index)) next
      r <- .C("SX_roc_pmin_adjust", as.double(m$value), as.double(opt$eps), p = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      .sx_rc(r$rc, "corrected p-value")
      k$p_adjusted[k$source == labs[s] & k$criterion == "min_p"] <- r$p
    }
    x@cutoffs <- k
    x@notes <- c(x@notes, paste0("cutoff = \"min_p\": p_adjusted is the p-value of the largest chi-square corrected for the choice of the threshold (Altman et al. 1994), fractions of positives between ",
                                 format(opt$eps), " and ", format(.sx_ew("complement", opt$eps))))
  }
  x
}

# the sensitivity and specificity observed at the bagged threshold (set by the bootstrap)
.roc_bagged <- function(x, y, xm, w) {
  k <- x@cutoffs
  if (is.null(k)) return(x)
  i <- which(k$criterion == "youden_bagged")
  if (!length(i)) return(x)
  p <- if (is.null(w)) .sx_ew("div", sum(y), length(y)) else .sx_ew("div", .sx_reduce("sum", w[y == 1L]), .sx_reduce("sum", w))
  for (j in i) {
    if (is.na(k$threshold[j])) next
    a <- .roc_at_cut(y, xm[, match(k$source[j], x@labels)], w, k$threshold[j])
    pv <- .roc_predictive(a[1L], a[2L], p)
    k$sensitivity[j] <- a[1L]; k$specificity[j] <- a[2L]; k$ppv[j] <- pv[1L]; k$npv[j] <- pv[2L]
  }
  x@cutoffs <- k
  x@notes <- c(x@notes, paste0("cutoff = \"youden_bagged\": the threshold is the mean of the Youden thresholds of the ", x@B, " bootstrap samples (Thiele & Hirschfeld 2021); its limits are percentiles of these"))
  x
}

# permutation test of the equality of two curves: paired (Venkatraman & Begg 1996) or of two samples (Venkatraman 2000)
.roc_venk <- function(y1, x1, y2, x2, paired, perm) {
  r <- .with_seed(perm$seed, .C("SX_roc_venkatraman", length(y1), as.integer(y1), as.double(x1), length(y2), as.integer(y2), as.double(x2), as.integer(paired),
                                0L, as.integer(perm$B), stat = double(1), p = double(1), 0L, double(1), rc = integer(1), use_r = as.integer(!.seed_core(perm$seed)),
                                seed = as.double(perm$seed), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(r$rc, "Venkatraman test")
  c(r$stat, r$p)
}

.roc_venk_pairs <- function(x, y, xm, perm) {
  m <- x@compare
  if (is.null(m)) stop("test = \"venkatraman\" compares predictors: give at least two", call. = FALSE)
  q <- vapply(seq_len(nrow(m)), function(i) .roc_venk(y, xm[, match(m$source1[i], x@labels)], y, xm[, match(m$source2[i], x@labels)], TRUE, perm), numeric(2L))
  m$venkatraman <- q[1L, ]; m$venkatraman_p <- q[2L, ]
  x@compare <- m
  x@notes <- c(x@notes, paste0("Venkatraman test of equal curves: ", perm$B, " permutations within subjects (Venkatraman & Begg 1996)"))
  x
}

# ---- two analyses ----------------------------------------------------------------------------------------------------------

#' Compare two ROC analyses
#'
#' Difference of the areas under two ROC curves made by separate calls of \code{\link{roc_curve}}, with the test of
#' equal areas and, for binary outcomes, the permutation test of equal curves.
#'
#' \strong{Use it when} the two curves come from different samples (two studies, two centres, two groups of subjects), or
#' from two analyses of the same subjects. \strong{Use something else when} the markers are in one data set: give them
#' together to \code{roc_curve(list(a = , b = ))}, which compares them directly.
#'
#' @param a,b results of \code{\link{roc_curve}} with one predictor each.
#' @param paired \code{TRUE} when the two analyses are of the same subjects in the same order, \code{FALSE} when the
#'   samples are independent; the default (\code{NULL}) is \code{TRUE} when both binary outcomes are identical. Two
#'   time-dependent analyses are taken as independent, with a warning when their numbers of subjects and events agree.
#' @param level confidence level.
#' @param B number of permutations of the Venkatraman test (at least 100); 0 leaves the test out.
#' @param seed,rng as in \code{\link{roc_curve}}.
#' @details For independent samples the variance of the difference is the sum of the two variances; for paired
#'   analyses of a binary outcome the variance of DeLong, DeLong and Clarke-Pearson (1988) with the covariance of the two
#'   areas is used. Time-dependent analyses are compared at their common times, for independent samples only, with the
#'   standard errors of the two analyses. The Venkatraman test (paired: Venkatraman and Begg 1996; independent:
#'   Venkatraman 2000) compares the whole curves and can reject when two areas are equal and the curves cross.
#' @return A data frame of class \code{data.frame}: time, auc1, auc2, diff, se, lower, upper, p, and for binary outcomes
#'   venkatraman and venkatraman_p.
#' @references DeLong ER, DeLong DM, Clarke-Pearson DL (1988). \emph{Biometrics} 44:837-845. Venkatraman ES, Begg CB (1996).
#' \emph{Biometrika} 83:835-848. Venkatraman ES (2000). \emph{Biometrics} 56:1134-1138.
#'
#' All references: \code{sx_references("roc_compare")}.
#' @seealso \code{\link{roc_curve}}.
#' @examples
#' set.seed(1)
#' y1 <- rbinom(100, 1, 0.5); x1 <- rnorm(100, y1)
#' y2 <- rbinom(120, 1, 0.5); x2 <- rnorm(120, 0.5 * y2)
#' a <- roc_curve(x1, outcome = y1, cutoff = NULL)
#' b <- roc_curve(x2, outcome = y2, cutoff = NULL)
#' roc_compare(a, b, B = 200, seed = 1)
#' @export
roc_compare <- function(a, b, paired = NULL, level = 0.95, B = 2000L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  given <- !is.null(seed)
  rng <- match.arg(rng)
  if (missing(a) || missing(b)) stop("roc_compare() takes two results of roc_curve(): roc_compare(a, b)", call. = FALSE)
  for (v in list(a, b)) if (!S7::S7_inherits(v, SurvXROC)) stop("a and b must be results of roc_curve()", call. = FALSE)
  if (length(a@labels) != 1L || length(b@labels) != 1L) stop("each analysis must have one predictor; several predictors of the same subjects are compared by roc_curve() itself", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B != round(B) || (B != 0 && B < 100)) stop("B must be 0 or a whole number >= 100", call. = FALSE)
  binary <- a@kind == "binary"
  if (a@kind != b@kind) stop("the two analyses are of different kinds (", a@kind, " and ", b@kind, ")", call. = FALSE)
  if (binary && (!is.null(a@smooth) || !is.null(b@smooth))) stop("smoothed curves are not compared; use smooth = \"none\"", call. = FALSE)
  same <- binary && identical(a@data$y, b@data$y)
  if (is.null(paired)) {
    paired <- same
    if (!binary && a@n == b@n && identical(a@times, b@times) && identical(a@events, b@events))
      warning("roc_compare(): both analyses have the same number of subjects and of events at every time. If they are of the same subjects, give both predictors to one call of roc_curve(), ",
              "which uses their correlation; here the samples are taken as independent (paired = FALSE states this and gives no warning)", call. = FALSE)
  }
  if (!isTRUE(paired) && !isFALSE(paired)) stop("paired must be TRUE, FALSE or NULL", call. = FALSE)
  z <- .sx_qnorm(.sx_upper_prob(level))
  if (paired) {
    if (!binary) stop("paired time-dependent analyses: give both predictors to one call of roc_curve()", call. = FALSE)
    if (!same) stop("paired = TRUE needs the same outcomes of the same subjects in both analyses", call. = FALSE)
    if (!is.null(a@data$w) || !is.null(b@data$w) || !is.null(a@data$cluster) || !is.null(b@data$cluster))
      stop("paired comparison of weighted or clustered analyses: give both predictors to one call of roc_curve()", call. = FALSE)
    y <- a@data$y
    r <- .roc_binary_core(y, c(a@data$x[, 1L], b@data$x[, 1L]), 2L, NULL, NULL)
    .sx_rc(r$rc, "ROC curve")
    t2 <- .roc_auc_table(r$auc, r$cov, c("a", "b"), NA_real_, level)$compare
    out <- data.frame(time = NA_real_, auc1 = r$auc[1L], auc2 = r$auc[2L], diff = t2$diff, se = t2$se, lower = t2$lower, upper = t2$upper, p = t2$p)
  } else {
    tm <- if (binary) NA_real_ else intersect(a@times, b@times)
    if (!length(tm)) stop("the two analyses have no time in common", call. = FALSE)
    ia <- if (binary) 1L else match(tm, a@auc$time); ib <- if (binary) 1L else match(tm, b@auc$time)
    d <- .sx_ew("sub", a@auc$auc[ia], b@auc$auc[ib])
    se <- .sx_ew("sqrt", .sx_ew("add", .sx_ew("mul", a@auc$se[ia], a@auc$se[ia]), .sx_ew("mul", b@auc$se[ib], b@auc$se[ib])))
    if (all(is.na(se))) stop("the analyses have no standard errors (roc_curve(interval = \"if\" or \"bootstrap\"))", call. = FALSE)
    p <- rep(NA_real_, length(d)); use <- which(is.finite(se) & se > 0)
    if (length(use)) p[use] <- .sx_ew("pvalue", d[use], se[use])
    h <- .sx_ew("mul", se, z)
    out <- data.frame(time = tm, auc1 = a@auc$auc[ia], auc2 = b@auc$auc[ib], diff = d, se = se, lower = .sx_ew("sub", d, h), upper = .sx_ew("add", d, h), p = p)
  }
  if (binary && B > 0) {
    if (!is.null(a@data$w) || !is.null(b@data$w) || !is.null(a@data$cluster) || !is.null(b@data$cluster))
      warning("roc_compare(): the Venkatraman test has no weighted or clustered form and is left out", call. = FALSE)
    else {
      seed <- .resolve_seed(seed, rng, need = TRUE); attr(out, "seed") <- as.integer(seed)
      q <- .roc_venk(a@data$y, a@data$x[, 1L], b@data$y, b@data$x[, 1L], paired, list(B = as.integer(B), seed = seed))
      out$venkatraman <- q[1L]; out$venkatraman_p <- q[2L]
    }
  }
  if (is.null(attr(out, "seed"))) seed <- NULL
  .sx_record(out, "roc_compare", environment(), c("a", "b"), given)
}

# ---- more than two classes -------------------------------------------------------------------------------------------------

SurvXMultiROC <- S7::new_class("SurvXMultiROC", package = "SurvX",
  properties = list(settings = S7::class_any, model_call = S7::class_any, classes = S7::class_character, counts = S7::class_numeric, type = S7::class_character,
                    pairs = S7::class_data.frame, auc = S7::class_data.frame, curves = S7::class_data.frame, level = S7::class_numeric,
                    B = S7::class_integer, notes = S7::class_character))

.roc_multi_core <- function(y, P, cw, nclass) {
  r <- .C("SX_roc_multiclass", length(y), nclass, as.integer(y), ncol(P), .rm(P), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
          a = double(nclass * nclass), M = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  r
}

#' Area under the ROC curve for more than two classes
#'
#' The measure \eqn{M} of Hand and Till (2001): the mean over all pairs of classes of the probability that the classes
#' of the pair are ordered correctly.
#'
#' \strong{Use it when} the outcome has three or more classes and a probability of every class (from a multinomial or
#' similar model) or one marker for ordered classes is to be judged. \strong{Use something else when} the outcome is
#' binary or a time to an event (\code{\link{roc_curve}}).
#'
#' @param x a matrix or data frame of the probabilities of the classes, one column per class (named like the classes, or
#'   in the order of the levels), or one numeric marker when the classes are ordered.
#' @param outcome the classes: a factor, a character vector or whole numbers; or the name of a column of \code{data}.
#' @param data data frame holding \code{outcome} (and \code{x} given as column names).
#' @param weights case weights (an extension of the measure).
#' @param level confidence level of the bootstrap interval.
#' @param B number of bootstrap samples (at least 100); 0 for no interval.
#' @param seed,rng as in \code{\link{roc_curve}}.
#' @details \eqn{A(i|j)} is the probability that a member of class \eqn{j} has a smaller probability of class \eqn{i}
#'   than a member of class \eqn{i} (ties one half); \eqn{A(i,j)} is the mean of \eqn{A(i|j)} and \eqn{A(j|i)}, and
#'   \eqn{M} the mean of \eqn{A(i,j)} over the \eqn{c(c-1)/2} pairs (Hand and Till 2001, equations 3 and 7). With one
#'   marker \eqn{A(i,j)} is the probability that the later class has the larger value, so values below 0.5 are possible
#'   (an extension). The measure does not depend on the proportions of the classes. No analytic variance is given by the
#'   source; the interval is the percentile bootstrap of the subjects.
#'
#' \strong{Interpreting the result:} 1 means that every pair of classes is separated completely, 0.5 that there is no
#' separation on average. The table of pairs shows which classes are hard to tell apart.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXMultiROC}: \code{auc} (M, se, lower, upper), \code{pairs} (class1, class2,
#'   a12, a21, auc), \code{curves} (the empirical curve of every ordered pair), \code{counts} and \code{notes}.
#' @references Hand DJ, Till RJ (2001). \emph{Machine Learning} 45:171-186.
#'
#' All references: \code{sx_references("roc_multiclass")}.
#' @seealso \code{\link{roc_curve}}.
#' @examples
#' set.seed(1)
#' y <- factor(sample(c("a", "b", "c"), 150, TRUE))
#' m <- rnorm(150, as.integer(y))
#' r <- roc_multiclass(m, y, B = 200, seed = 1)
#' r
#' plot(r)
#' @aliases SurvXMultiROC
#' @export
roc_multiclass <- function(x, outcome, data = NULL, weights = NULL, level = 0.95, B = 1000L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); rng <- match.arg(rng)
  if (!is.null(data)) outcome <- .sx_column(outcome, data, "outcome")
  if (is.character(x) && !is.null(data)) {
    if (!all(x %in% names(data))) stop("x names columns that are not in data", call. = FALSE)
    x <- if (length(x) == 1L) data[[x]] else data[x]
  }
  if (!is.atomic(outcome) || is.matrix(outcome)) stop("outcome must be a vector with the class of every subject", call. = FALSE)
  if (!(is.numeric(x) || is.data.frame(x))) stop("x must be numeric: a matrix of class probabilities or one marker", call. = FALSE)
  if (anyNA(outcome)) stop("outcome has missing values", call. = FALSE)
  f <- droplevels(as.factor(outcome))
  classes <- levels(f); nclass <- length(classes); n <- length(f)
  if (nclass < 3L) stop("outcome has ", nclass, " classes; with two classes use roc_curve(x, outcome = )", call. = FALSE)
  if (is.data.frame(x)) x <- as.matrix(x)
  type <- if (is.null(dim(x))) "marker" else "probabilities"
  P <- if (type == "marker") matrix(x, ncol = 1L) else x
  if (!is.numeric(P)) stop("x must be numeric: a matrix of class probabilities or one marker", call. = FALSE)
  if (nrow(P) != n) stop("x has ", nrow(P), " rows but outcome has ", n, " values", call. = FALSE)
  if (any(!is.finite(P))) stop("x has missing or infinite values", call. = FALSE)
  if (type == "probabilities") {
    if (ncol(P) != nclass) stop("x has ", ncol(P), " columns but outcome has ", nclass, " classes: give one column per class", call. = FALSE)
    if (!is.null(colnames(P)) && all(classes %in% colnames(P))) P <- P[, classes, drop = FALSE]
    else if (!is.null(colnames(P)) && !all(grepl("^V?[0-9]+$", colnames(P)))) stop("the columns of x are not named like the classes (", paste(classes, collapse = ", "), ")", call. = FALSE)
  }
  des <- .assess_design(weights, NULL, data, n, "roc_multiclass")
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B != round(B) || (B != 0 && B < 100)) stop("B must be 0 or a whole number >= 100", call. = FALSE)
  y <- as.integer(f) - 1L
  r <- .roc_multi_core(y, P, des$w, nclass)
  if (r$rc == -3L) stop("every class needs at least one subject with a positive weight", call. = FALSE)
  .sx_rc(r$rc, "multiclass AUC")
  A <- matrix(r$a, nclass, nclass, byrow = TRUE)
  ij <- utils::combn(nclass, 2L)
  a12 <- A[cbind(ij[1L, ], ij[2L, ])]; a21 <- A[cbind(ij[2L, ], ij[1L, ])]
  pairs <- .df(list(class1 = classes[ij[1L, ]], class2 = classes[ij[2L, ]], a12 = a12, a21 = a21, auc = .sx_ew("mul", .sx_ew("add", a12, a21), 0.5)))
  # the curves of the ordered pairs: cases class i, controls class j, by the probability of class i (the marker: the later class)
  directed <- if (type == "marker") rbind(ij[2L, ], ij[1L, ]) else cbind(ij, ij[2:1, , drop = FALSE])
  room <- ncol(directed) / nclass * 2 * n + ncol(directed)              # (c - 1) n for every set of c (c - 1) / 2 pairs, and one point more for every pair
  q <- .C("SX_roc_pairs", as.integer(n), nclass, y, ncol(P), .rm(P), as.integer(!is.null(des$w)), if (is.null(des$w)) double(1) else as.double(des$w),
          m = integer(ncol(directed)), sens = double(room), spec = double(room), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(q$rc, "ROC curve")
  cases <- classes[directed[1L, ]]; controls <- classes[directed[2L, ]]; k <- seq_len(sum(q$m))
  curves <- .df(list(pair = rep(paste0(cases, " vs ", controls), q$m), cases = rep(cases, q$m), controls = rep(controls, q$m), sensitivity = q$sens[k], specificity = q$spec[k]))
  se <- lower <- upper <- NA_real_; notes <- character(0)
  if (B > 0) {
    seed <- .resolve_seed(seed, rng, need = TRUE)
    draws <- .sx_resample(n, B, seed)
    M_b <- vapply(seq_len(B), function(b) {
      rr <- draws[b, ]
      q <- .roc_multi_core(y[rr], P[rr, , drop = FALSE], des$w[rr], nclass)
      if (q$rc == 0L) q$M else NA_real_
    }, numeric(1))
    s <- .sx_boot_summary(matrix(M_b, 1L), as.integer(B), 1L, level, finite_only = TRUE)
    se <- s$sd; lower <- s$lower; upper <- s$upper
    bad <- sum(is.na(M_b))
    notes <- paste0("percentile interval from ", B, " bootstrap samples of the subjects", if (bad) paste0("; ", bad, " samples without a subject of every class were left out"))
  }
  if (type == "marker") notes <- c(notes, "one marker for ordered classes: A(i, j) is the probability that the later class has the larger value (an extension of Hand & Till 2001)")
  if (!is.null(des$w)) notes <- c(notes, "case weights: the weighted Mann-Whitney statistic (an extension)")
  SurvXMultiROC(model_call = cl, settings = .sx_settings(), classes = classes, counts = as.numeric(table(f)), type = type, pairs = pairs,
                auc = .df(list(auc = r$M, se = se, lower = lower, upper = upper)), curves = curves, level = level, B = as.integer(B), notes = as.character(notes))
}

.roc_multi_lines <- function(x) {
  a <- x@auc
  tab <- data.frame(class1 = x@pairs$class1, class2 = x@pairs$class2, "A(1|2)" = .num(x@pairs$a12, 3L), "A(2|1)" = .num(x@pairs$a21, 3L),
                    A = .num(x@pairs$auc, 3L), check.names = FALSE, stringsAsFactors = FALSE)
  c(paste0("Multiclass AUC (Hand & Till 2001): ", sum(x@counts), " subjects, ", length(x@classes), " classes (",
           paste0(x@classes, ": ", x@counts, collapse = ", "), ")"),
    paste0("  input: ", if (x@type == "marker") "one marker for ordered classes" else "probabilities of the classes"), "",
    paste0("M = ", .num(a$auc, 3L), if (is.finite(a$lower)) paste0(" (", .pct(x@level), " CI ", .num(a$lower, 3L), " to ", .num(a$upper, 3L), ")")),
    "", "Pairs of classes:", .table_lines(tab), if (length(x@notes)) c("", paste0("Note: ", x@notes)))
}
S7::method(print, SurvXMultiROC) <- function(x, ...) { cat(.roc_multi_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXMultiROC) <- function(object, ...) object
S7::method(as.data.frame, SurvXMultiROC) <- function(x, row.names = NULL, optional = FALSE, what = c("pairs", "auc", "curves"), ...) {
  what <- match.arg(what)
  switch(what, pairs = x@pairs, auc = x@auc, curves = x@curves)
}

.roc_multi_plot_data <- function(x, show_legend, reference, col, lty, lwd) {
  d <- x@curves
  g <- unique(d$pair)
  auc <- c(x@pairs$a12, x@pairs$a21); names(auc) <- c(paste0(x@pairs$class1, " vs ", x@pairs$class2), paste0(x@pairs$class2, " vs ", x@pairs$class1))
  lab <- paste0(g, " (A ", .num(auc[g], 3L), ")")
  d$group <- factor(lab[match(d$pair, g)], levels = lab)
  d$fpr <- .sx_ew("complement", d$specificity)
  K <- length(g)
  list(data = d, labels = lab, col = rep_len(if (is.null(col)) .roc_col[(seq_len(K) - 1L) %% 6L + 1L] else col, K),
       lty = rep_len(if (is.null(lty)) (seq_len(K) - 1L) %% 6L + 1L else lty, K), st = .roc_style(show_legend, reference, col, lty, lwd))
}
.roc_multi_text <- function(x) list(title = "ROC curves of the pairs of classes", sub = paste0("Hand & Till; M = ", .num(x@auc$auc, 3L)),
                                    xlab = "1 - specificity", ylab = "sensitivity")
.roc_multi_caption <- "\"i vs j\": cases are class i, controls class j, ranked by the probability of class i (or by the marker). The dotted diagonal is no separation."

S7::method(plot, SurvXMultiROC) <- function(x, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                            legend = TRUE, reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  .sx_check_args()
  p <- .roc_multi_plot_data(x, legend, reference, col, lty, lwd)
  cap <- if (inherits(caption, "sx_auto")) .roc_multi_caption else caption
  lb <- .sx_override(.roc_multi_text(x), title, subtitle, xlab, ylab)
  ln <- if (is.null(cap)) character(0) else strwrap(cap, 90)
  leg_plan <- if (p$st$legend) .sx_legend_plan(p$labels, 0.8) else list(lines = 0)
  op <- graphics::par(mar = c(max(6.4, 4.8 + 0.9 * length(ln)) + leg_plan$lines, 4.2, 3.2, 1)); on.exit(graphics::par(op))
  str_or <- function(v) if (is.null(v)) "" else v
  .sx_canvas(list(...), NA, xlim = c(0, 1), ylim = c(0, 1), xlab = str_or(lb$xlab), ylab = str_or(lb$ylab), asp = 1)
  if (p$st$reference) graphics::abline(0, 1, lty = 3, col = "grey50")
  for (k in seq_along(p$labels)) { r <- p$data[p$data$group == p$labels[k], , drop = FALSE]; graphics::lines(r$fpr, r$sensitivity, col = p$col[k], lty = p$lty[k], lwd = p$st$lwd) }
  if (p$st$legend) .sx_legend_below(p$labels, col = p$col, lty = p$lty, lwd = p$st$lwd, cex = 0.8)
  .sx_title(lb$title, line = 1.6)
  .sx_mtext(lb$sub, side = 3, line = 0.4, cex = 0.8, col = "grey30")
  for (i in seq_along(ln)) graphics::mtext(ln[i], side = 1, line = 4.1 + 0.9 * (i - 1L), cex = 0.7, col = "grey30", adj = 0)
  invisible(x)
}

S7::method(.autoplot_generic, SurvXMultiROC) <- function(object, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                                         legend = TRUE, reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  p <- .roc_multi_plot_data(object, legend, reference, col, lty, lwd)
  cap <- if (inherits(caption, "sx_auto")) .roc_multi_caption else caption
  lb <- .sx_override(.roc_multi_text(object), title, subtitle, xlab, ylab)
  gg <- function(nm) getExportedValue("ggplot2", nm)
  aes <- gg("aes")
  gg("ggplot")(p$data, aes(x = .data$fpr, y = .data$sensitivity, colour = .data$group, linetype = .data$group)) +
    (if (p$st$reference) gg("geom_abline")(slope = 1, intercept = 0, linetype = 3, colour = "grey50")) +
    gg("geom_path")(linewidth = .sx_ew("mul", p$st$lwd, 0.45)) + gg("coord_equal")(xlim = c(0, 1), ylim = c(0, 1)) +
    gg("scale_colour_manual")(values = stats::setNames(p$col, p$labels), name = NULL) +
    gg("scale_linetype_manual")(values = stats::setNames(p$lty, p$labels), name = NULL) +
    gg("labs")(title = lb$title, subtitle = lb$sub, x = lb$xlab, y = lb$ylab, caption = if (!is.null(cap)) paste(strwrap(cap, 72), collapse = "\n")) +
    gg("theme_minimal")(base_size = 12) + gg("theme")(legend.position = if (p$st$legend) "bottom" else "none", legend.direction = "vertical")
}

# ---- power and sample size -------------------------------------------------------------------------------------------------

#' Sample size and power of tests of the area under an ROC curve
#'
#' Number of subjects, power or detectable accuracy of a test of one ROC curve against a fixed value, or of the
#' difference of two curves from independent or paired samples (Hanley and McNeil 1982; Obuchowski and McClish 1997).
#'
#' \strong{Use it when} a study of the accuracy of a marker is planned. \strong{Use something else when} the outcome is a
#' time to an event (\code{\link{sample_size_surv}}).
#'
#' @param auc the accuracy under the alternative (one curve) or of the second test (two curves): area, partial area or
#'   sensitivity according to \code{index}.
#' @param null value under the null hypothesis (one curve), or accuracy of the first test (two curves).
#' @param cases number of cases; give it to compute the power or the detectable accuracy.
#' @param power target power. Exactly one of \code{auc}, \code{cases} and \code{power} is left \code{NULL} and solved
#'   for.
#' @param design \code{"one"} curve, two \code{"independent"} samples or two \code{"paired"} tests of the same subjects.
#' @param method \code{"obuchowski"} (binormal; default) or \code{"hanley"} (exponential; area only, not paired).
#' @param index \code{"auc"}, \code{"pauc"} (partial area between the false positive rates \code{fpr}) or
#'   \code{"sensitivity"} (at the false positive rate \code{fpr}; \code{auc} and \code{null} are then sensitivities
#'   between 0 and 1, and the test compares their normal quantiles).
#' @param ratio controls per case.
#' @param alpha significance level.
#' @param sides 1 or 2.
#' @param b,b_null ratio of the standard deviations (controls over cases) of the binormal model under the alternative and
#'   under the null hypothesis.
#' @param fpr false positive rates: two limits for \code{"pauc"}, one value for \code{"sensitivity"}.
#' @param correlation correlations of the two paired tests in controls and cases (two numbers), for \code{"paired"}.
#' @details With the method of Obuchowski and McClish the number of cases is
#'   \eqn{[z_\alpha \sqrt{V_0} + z_\beta \sqrt{V_1}]^2 / \delta^2}{(z_a sqrt(V0) + z_b sqrt(V1))^2 / delta^2}
#'   (their equation 2) with the variances of their equations 4 and 5 and Table I. \code{pROC::power.roc.test} uses rounded
#'   constants of the same formula, so the numbers differ slightly. The variance leaves
#'   out the covariance of the two estimated parameters of the curve, as the authors propose (their sections 3.1 and 4). For areas
#'   and for sensitivities at a false positive rate below 0.5 the numbers are therefore cautious: with 200 cases and 200 controls
#'   the sensitivities 0.6 and 0.75 at the rate 0.1 have the power 0.76 by the formula and 0.93 in 200000 simulated trials (normal
#'   values, curve from means and standard deviations, test of exact size), the areas 0.7 and 0.8 have 0.97 and 0.99. Above 0.5 the
#'   formula is slightly optimistic (sensitivities 0.8 and 0.9 at the rate 0.7: 0.98 and 0.97). With the method of Hanley and
#'   McNeil the variance is that of the exponential model and the smallest number of cases that reaches the power is returned.
#'
#' \strong{Interpreting the result:} the numbers hold for the assumed accuracy, ratio of standard deviations and, for
#' paired tests, correlations; examine their effect with several values.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXPower}; \code{result} has power, cases, controls, total and the unrounded number
#'   of cases.
#' @references Hanley JA, McNeil BJ (1982). \emph{Radiology} 143:29-36.
#'
#' Obuchowski NA, McClish DK (1997). \emph{Statistics in Medicine} 16:1529-1542.
#'
#' All references: \code{sx_references("roc_power")}.
#' @seealso \code{\link{roc_curve}}, \code{\link{sample_size_surv}}.
#' @examples
#' roc_power(auc = 0.8, null = 0.7, power = 0.9)
#' r <- roc_power(auc = 0.85, null = 0.75, power = 0.8, design = "paired", correlation = c(0.5, 0.5))
#' r
#' plot(r)
#' @export
roc_power <- function(auc = NULL, null = 0.5, cases = NULL, power = NULL, design = c("one", "independent", "paired"), method = c("obuchowski", "hanley"),
                      index = c("auc", "pauc", "sensitivity"), ratio = 1, alpha = 0.05, sides = 2, b = 1, b_null = 1, fpr = NULL, correlation = NULL) {
  .sx_check_args()
  cl <- match.call()
  design <- match.arg(design); method <- match.arg(method); index <- match.arg(index)
  if (sum(is.null(auc), is.null(cases), is.null(power)) != 1L) stop("give two of auc, cases and power: the third is computed", call. = FALSE)
  one <- function(v, what) if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || !is.finite(v))) stop(what, " must be one number", call. = FALSE)
  one(auc, "auc"); one(null, "null"); one(cases, "cases"); one(power, "power"); one(ratio, "ratio"); one(alpha, "alpha"); one(b, "b"); one(b_null, "b_null")
  if (!is.null(power) && !(power > 0 && power < 1)) stop("power must be between 0 and 1", call. = FALSE)
  if (!is.null(cases) && (cases < 2 || cases != round(cases))) stop("cases must be a whole number of at least 2", call. = FALSE)
  if (!sides %in% c(1, 2)) stop("sides must be 1 or 2", call. = FALSE)
  if (method == "hanley" && (index != "auc" || design == "paired")) stop("method = \"hanley\" covers the area of one curve or of two independent samples; use method = \"obuchowski\"", call. = FALSE)
  if (index == "auc" && !is.null(fpr)) stop("fpr is used only with index = \"pauc\" or \"sensitivity\"", call. = FALSE)
  if (index == "pauc" && (!is.numeric(fpr) || length(fpr) != 2L || anyNA(fpr))) stop("index = \"pauc\" needs fpr, the two limits of the false positive rate", call. = FALSE)
  if (index == "sensitivity" && (!is.numeric(fpr) || length(fpr) != 1L || anyNA(fpr))) stop("index = \"sensitivity\" needs fpr, one false positive rate", call. = FALSE)
  if (design == "paired" && (!is.numeric(correlation) || length(correlation) != 2L || anyNA(correlation)))
    stop("design = \"paired\" needs correlation, the correlations of the two tests among controls and among cases", call. = FALSE)
  if (design != "paired" && !is.null(correlation)) stop("correlation is used only with design = \"paired\"", call. = FALSE)
  s <- list(type = "roc", method = method, design = design, index = index, null = as.double(null), auc = auc, cases = cases, power = power, ratio = as.double(ratio),
            alpha = as.double(alpha), sides = as.integer(sides), b = as.double(b), b_null = as.double(b_null), fpr = fpr, correlation = correlation,
            solve = if (is.null(cases)) "cases" else if (is.null(power)) "power" else "auc")
  o <- .roc_power_eval(s)
  res <- data.frame(power = o[4L], auc = o[5L], null = as.double(null), cases = o[1L], controls = o[2L], total = .sx_ew("add", o[1L], o[2L]), cases_unrounded = o[3L])
  SurvXPower(model_call = cl, kind = if (s$solve == "cases") "sample_size" else "power", settings = s, result = res, details = NULL)
}

# out of the core: cases, controls, unrounded cases, power, alternative, V0, V1, ref
.roc_power_eval <- function(s, cases = s$cases, auc = s$auc, power = s$power) {
  cc <- switch(s$index, auc = c(0, 1), pauc = s$fpr, sensitivity = c(s$fpr, 1))
  par <- c(s$null, if (is.null(auc)) 0 else auc, s$b_null, s$b, s$ratio, s$alpha, s$sides, if (is.null(power)) 0.5 else power,
           if (is.null(cases)) 0 else cases, cc, if (is.null(s$correlation)) c(0, 0) else s$correlation)
  solve <- if (is.null(cases)) 0L else if (is.null(auc)) 2L else 1L
  r <- .C("SX_roc_power", match(s$design, c("one", "independent", "paired")) - 1L, match(s$method, c("hanley", "obuchowski")) - 1L,
          match(s$index, c("auc", "pauc", "sensitivity")) - 1L, solve, as.double(par), 13L, out = double(8L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L) stop("there is no solution: the power cannot be reached with these values", call. = FALSE)
  if (r$rc == -2L) stop("a value is out of range: auc and null must be attainable values of the index and differ, b and b_null positive, correlation between -1 and 1, 0 < alpha < 1", call. = FALSE)
  .sx_rc(r$rc, "ROC power")
  r$out
}

.roc_power_index <- function(s) switch(s$index, auc = "area under the curve", pauc = paste0("partial area (false positive rates ", format(s$fpr[1L]), " to ", format(s$fpr[2L]), ")"),
                                       sensitivity = paste0("sensitivity at false positive rate ", format(s$fpr), ", tested on the normal quantile scale"))
.roc_power_how <- function(s) if (s$method == "hanley") "Hanley & McNeil 1982" else "Obuchowski & McClish 1997"
.roc_power_design <- function(s) switch(s$design, one = "one ROC curve against a fixed value", independent = "two ROC curves, independent samples", paired = "two ROC curves, paired tests")

.roc_power_lines <- function(x) {
  s <- x@settings; r <- x@result
  c(paste0(if (x@kind == "sample_size") "Sample size" else "Power", " for ", .roc_power_design(s), " (", .roc_power_how(s), ")"),
    paste0("  index: ", .roc_power_index(s), "; ", if (s$design == "one") "null value " else "first test ", format(.sx_signif(s$null, 4L)), "; ",
           if (s$design == "one") "alternative " else "second test ", format(.sx_signif(r$auc, 4L)), if (s$solve == "auc") " (detectable)"),
    paste0("  ", if (s$sides == 2L) "two" else "one", "-sided alpha ", format(s$alpha), "; ", format(s$ratio), " controls per case",
           if (!is.null(s$correlation)) paste0("; correlations (controls, cases) ", paste(format(s$correlation), collapse = ", "))), "",
    .table_lines(data.frame(power = .num(r$power), cases = format(r$cases), controls = format(r$controls), total = format(r$total), stringsAsFactors = FALSE)))
}

# figures of a result of roc_power(): power against the number of cases (what = "n") or against the accuracy (what = "hr"),
# the number of cases against the accuracy ("size_hr") or the power ("size_power")
.roc_power_spec <- function(x, what) {
  s <- x@settings; r <- x@result
  sub <- paste0(.roc_power_design(s), "; ", .roc_power_index(s), "; ", .roc_power_how(s), "; ", if (s$sides == 2L) "two" else "one", "-sided alpha = ", format(s$alpha))
  name <- switch(s$index, auc = "AUC", pauc = "Partial area", sensitivity = "Sensitivity")
  if (what %in% c("size_hr", "hr") && s$index == "auc") grid <- .sx_seq(.sx_ew("add", s$null, .sx_ew("mul", .sx_ew("sub", r$auc, s$null), 0.5)),
                                                     .sx_reduce("min", c(0.99, .sx_ew("add", s$null, .sx_ew("mul", .sx_ew("sub", r$auc, s$null), 1.5)))), 30L)
  else if (what %in% c("size_hr", "hr")) grid <- .sx_seq(.sx_ew("add", s$null, .sx_ew("mul", .sx_ew("sub", r$auc, s$null), 0.5)), r$auc, 30L)
  if (what == "n") {
    g <- unique(.sx_ew("ceiling", .sx_seq(.sx_ew("mul", r$cases, 0.25), .sx_ew("mul", r$cases, 2), 40L)))
    g <- g[g >= 2]
    y <- vapply(g, function(v) .roc_power_eval(s, cases = v, auc = r$auc, power = NULL)[4L], numeric(1))
    return(list(x = g, y = y, xlab = "Number of cases", ylab = "Power", title = "Power against the number of cases", sub = sub, logx = FALSE, logy = FALSE,
                ylim = c(0, 1), point = c(r$cases, r$power), hline = r$power, hlab = paste0("power ", format(.sx_signif(r$power, 3L))), nul = NULL))
  }
  if (what == "hr") {
    y <- vapply(grid, function(v) .roc_power_eval(s, cases = r$cases, auc = v, power = NULL)[4L], numeric(1))
    return(list(x = grid, y = y, xlab = name, ylab = "Power", title = paste0("Power against the ", if (s$index == "auc") name else tolower(name)), sub = paste0(sub, "; ", r$cases, " cases"),
                logx = FALSE, logy = FALSE, ylim = c(0, 1), point = c(r$auc, r$power), hline = r$power, hlab = paste0("power ", format(.sx_signif(r$power, 3L))), nul = NULL))
  }
  if (what == "size_hr") {
    y <- vapply(grid, function(v) .roc_power_eval(s, cases = NULL, auc = v, power = r$power)[1L], numeric(1))
    return(list(x = grid, y = y, xlab = name, ylab = "Number of cases", title = paste0("Cases needed against the ", if (s$index == "auc") name else tolower(name)), sub = paste0(sub, "; power ", format(.sx_signif(r$power, 3L))),
                logx = FALSE, logy = TRUE, ylim = NULL, point = c(r$auc, r$cases), hline = NULL, nul = NULL))
  }
  g <- .sx_seq(0.5, 0.99, 30L)
  y <- vapply(g, function(p) .roc_power_eval(s, cases = NULL, auc = r$auc, power = p)[1L], numeric(1))
  list(x = g, y = y, xlab = "Power", ylab = "Number of cases", title = "Cases needed against the power", sub = sub, logx = FALSE, logy = FALSE, ylim = NULL,
       point = c(r$power, r$cases), hline = NULL, nul = NULL)
}
