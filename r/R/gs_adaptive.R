# Adaptive two-stage designs (R8b, stage S9, slice 1): combination tests and conditional error functions (Wassmer and Brannath 2016, ch. 6),
# the conditional rejection probability of a group-sequential design (CRP principle). Layout only: every number comes from `sc_ad_*` of the core.

.ad_tests <- c(inverse_normal = 1L, fisher = 0L, circular = 2L)
.ad_label <- c(inverse_normal = "weighted inverse normal combination test", fisher = "Fisher's product combination test",
               circular = "circular conditional error function (Proschan and Hunsberger)")

#' Two-stage adaptive design: combination test or conditional error function
#'
#' @description
#' Plans a two-stage adaptive design for a one-sided hypothesis: the levels of the first stage (early rejection and stopping for
#' futility) and the critical value of the combination of the two stage-wise p-values, such that the type I error is
#' \code{alpha} whatever rule is used at the interim analysis to change the second stage (sample size, number of events, test).
#'
#' \strong{Use it when} the design of the second stage (for example the number of events) may be changed after seeing the interim
#' data without losing control of the type I error, and the p-values of the two stages come from independent data (for survival data
#' the independent increments of the log-rank statistic, see Details).
#'
#' \strong{Use something else when} the design is fixed in advance and only the boundaries matter (\code{\link{gs_design}}, which is
#' more efficient because its statistic is not a combination), or when only the conditional power of a running group-sequential
#' trial is wanted (\code{\link{cond_power}}).
#'
#' @details Let \eqn{p_1} and \eqn{p_2} be the one-sided p-values of the first and second stage. The trial stops after the first stage
#' with rejection of the null hypothesis when \eqn{p_1 \le \alpha_1}{p1 <= alpha1}, stops with retention when \eqn{p_1 > \alpha_0}{p1 > alpha0}
#' (\code{futility}), and otherwise continues; after the second stage the null hypothesis is rejected when the combination statistic
#' reaches its critical value. The combination statistics are
#' \itemize{
#'   \item \code{"fisher"}: \eqn{p_1 p_2^w \le c}{p1 * p2^w <= c}; with \code{weight} \eqn{w = 1} Fisher's product test (Bauer and Koehne 1994;
#'     Wassmer and Brannath 2016, sec. 6.2.2), otherwise the weighted version (sec. 6.2.3). The first-stage level cannot be smaller than
#'     \eqn{c} (the test rejects at the first stage whenever \eqn{p_1 \le c}{p1 <= c}, whatever \eqn{p_2}{p2}).
#'   \item \code{"inverse_normal"}: \eqn{w_1 \Phi^{-1}(1-p_1) + w_2 \Phi^{-1}(1-p_2) \ge u}{w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2) >= u} with
#'     \eqn{w_1^2 + w_2^2 = 1}{w1^2 + w2^2 = 1} (Lehmacher and Wassmer 1999; sec. 6.2.4). The weights are fixed in advance, usually
#'     from the planned information (\eqn{w_1 = \sqrt{t_1}}{w1 = sqrt(t1)}); the pair of statistics has the distribution of a two-stage
#'     group-sequential test, so the levels come from the recursion of \code{\link{gs_design}}.
#'   \item \code{"circular"}: the conditional error function \eqn{A(p_1) = 1 - \Phi(\sqrt{u^2 - z_1^2})}{A(p1) = 1 - pnorm(sqrt(u^2 - z1^2))}
#'     of Proschan and Hunsberger (1995; sec. 6.3.1), rejection when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}.
#' }
#' The levels satisfy the condition (6.1) of Wassmer and Brannath (2016): the probability of rejecting at either stage under the null
#' hypothesis equals \code{alpha}, because \eqn{p_1}{p1} and \eqn{p_2}{p2} are independent and uniform under the null hypothesis whatever the
#' interim adaptation (the conditional invariance principle, sec. 6.1). With \code{alpha1 = NULL} and \code{equal_levels = FALSE} the
#' critical value is that of the test without early rejection and \eqn{\alpha_1}{alpha1} follows (Table 6.1 for Fisher's test, the example
#' of eq. 6.8 for the inverse normal test, Table 6.4 for the circular function); \code{equal_levels = TRUE} gives equal local levels
#' at the two stages (Pocock type, Table 6.2); a number in \code{alpha1} fixes the first-stage level and the critical value follows.
#' With \code{futility = 1} there is no stopping for retention; the inverse normal test then has no early rejection (\eqn{\alpha_1 = 0}{alpha1 = 0})
#' unless \code{alpha1} is given. Stopping for futility is binding: the type I error is controlled only if the rule is obeyed.
#' With survival data the statistics of the two stages are not from independent subjects; the independent increments of the
#' log-rank statistic give approximately independent stage-wise p-values (Wassmer and Brannath 2016, sec. 9.1.1).
#'
#' @param test \code{"inverse_normal"} (default), \code{"fisher"} or \code{"circular"}.
#' @param alpha one-sided type I error, in (0, 0.5). Default 0.025.
#' @param futility \eqn{\alpha_0}{alpha0}: the trial stops and retains the null hypothesis when the first-stage p-value exceeds it.
#'   Default 1 (no stopping), and 0.5 for \code{"circular"}, which needs a value up to 0.5.
#' @param alpha1 first-stage rejection level, or \code{NULL} (default) to compute it from the level condition. Not available for \code{"circular"}.
#' @param equal_levels logical; use equal local levels at the two stages (Pocock type). Not with \code{alpha1}; not for \code{"circular"}.
#' @param weight exponent \eqn{w > 0}{w > 0} of the weighted Fisher test (default 1), or first-stage weight \eqn{w_1}{w1} in (0, 1) of the
#'   inverse normal test (default \eqn{\sqrt{1/2}}{sqrt(1/2)}, equal information at the two stages); not used by \code{"circular"}.
#' @param grid accuracy of the numerical integration of the inverse normal test, a whole number from 6 to 64; the default is that of \code{\link{gs_design}}. No effect with the other tests.
#' @param k number of stages, a whole number from 2 to 6 (default 2). With \code{k} greater than 2 the design is a multi-stage combination test
#'   (Wassmer and Brannath 2016, eq. 6.17-6.19) and \code{alpha1}, \code{equal_levels} and \code{weight} are replaced by \code{weights},
#'   \code{boundary}, \code{method} and \code{cum_alpha}; \code{"circular"} exists only for \code{k = 2}.
#' @param weights inverse normal test with \code{k > 2}: the \code{k} stage weights, \eqn{\sum w_j^2 = 1}{sum(w^2) = 1}, fixed before the first interim
#'   analysis; default equal weights \eqn{\sqrt{1/k}}{sqrt(1/k)}. The information fractions of the boundaries are the cumulative sums of \eqn{w_j^2}{w_j^2}.
#' @param boundary inverse normal test with \code{k > 2}: spending function of the boundaries, \code{"obf"} (default), \code{"pocock"}, \code{"hsd"} or \code{"kim_demets"}
#'   (Lan-DeMets families as in \code{\link{gs_design}}); \code{boundary_par} is the parameter of \code{"hsd"} and \code{"kim_demets"}.
#' @param boundary_par parameter of the spending function \code{"hsd"} or \code{"kim_demets"}; \code{NULL} (default) takes the default of \code{\link{gs_design}}.
#' @param method Fisher's test with \code{k > 2}: \code{"equal_alpha"} (default; equal local levels at all stages), \code{"full_alpha"} (local level \code{alpha}
#'   at the last stage, equal levels before) or \code{"user"} (cumulative errors \code{cum_alpha}); the names follow \pkg{rpact}.
#' @param cum_alpha Fisher's test, \code{method = "user"}: the cumulative errors spent up to each stage, non-decreasing, the last equal to \code{alpha}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXAdaptiveDesign}. With \code{k > 2}, \code{as.data.frame()} gives one row per stage (\code{stage},
#'   \code{critical_value}: the threshold on the product of the p-values of the first stages for Fisher's test, the boundary of the combined \eqn{z}{z} statistic
#'   for the inverse normal test; \code{alpha0}, \code{stage_error}, \code{cumulative_error}); \code{cond_error()}, \code{adaptive_analysis()},
#'   \code{cp_futility()} and the figures are for \code{k = 2} only and stop with a message for \code{k > 2}; \code{adaptive_inference()} then takes the p-values in \code{p} (inverse normal test). With \code{k = 2}, \code{as.data.frame()} gives one row with the test, \code{alpha},
#'   \code{alpha1}, \code{alpha0} (futility), \code{critical_value} (product scale \eqn{c} for Fisher's test, \eqn{z} scale \eqn{u} for the
#'   others), \code{alpha2} (second-stage local level: the probability under the null hypothesis that the combination statistic reaches its critical
#'   value; not defined for the circular function) and \code{weight}. \code{plot()} and \code{autoplot()} draw the rejection region
#'   (\code{what = "region"}) or the conditional error function (\code{what = "cef"}), with the futility level where the design has one
#'   (\code{futility < 1}); \code{\link{cond_error}} evaluates the conditional error function. \code{print()} ends with the source of the method.
#' @section Interpreting the result:
#' The conditional error function \eqn{A(p_1)}{A(p1)} is the probability, under the null hypothesis, of rejecting at the end given the
#' first-stage p-value; the second stage may be redesigned in any way (more or fewer events, a different test statistic) as long as its
#' p-value is computed from new independent data and the null hypothesis is rejected when it is at most \eqn{A(p_1)}{A(p1)}. The figure of the rejection
#' region shows the pairs of p-values that lead to rejection: the vertical strip on the left is early rejection, the strip on the right
#' (beyond the futility level) is stopping with retention.
#' Fisher's test and the circular function have heavier tails than the inverse normal test: with a large first-stage p-value a small second-stage
#' p-value rejects more easily, and conversely; the inverse normal test is closer to the usual sequential z-test (Wassmer and Brannath 2016, sec. 6.2.4).
#' @section Assumptions and how to check them:
#' The two stage-wise p-values are independent and uniform under the null hypothesis (or at least conditionally stochastically
#' larger than uniform) whatever the adaptation of the second stage; for survival data this holds approximately for the
#' independent increments of the log-rank statistic, with a large enough number of events in each stage. The weights of the inverse
#' normal test and the whole decision rule are fixed before the interim analysis. The type I error is controlled only if the
#' rule for stopping for futility is obeyed.
#' @section Messages and common problems:
#' \code{is available only for two-stage designs}: the function needs the conditional error function of the second stage, which for a later stage depends on
#' all earlier p-values; use a design with \code{k = 2} or \code{as.data.frame()}. \code{stopping for futility is not built for the inverse normal test with more than two stages}:
#' use Fisher's test, which takes one retention level per interim analysis, or no futility. \code{no adaptive design with these arguments}: the requested first-stage level is below the intrinsic boundary of Fisher's test
#' (\eqn{\alpha_1 < c}{alpha1 < c}), or \code{futility} is too small for the test to reach \code{alpha}. \code{'futility' ... circular}: the circular function
#' needs \eqn{\alpha_0 \le 0.5}{alpha0 <= 0.5}. \code{belong to the inverse normal test} or to that of Fisher: with more than two stages an
#' argument of the other test was given. \code{needs a first-stage level}: the inverse normal test without futility has no early rejection;
#' the first-stage level is then 0 and the first stage never rejects.
#' @section Works with:
#' \code{\link{cond_error}}, \code{\link{adaptive_analysis}} (conditional power and re-assessment of the second stage at the interim analysis),
#' \code{\link{cp_futility}} (the futility level from a conditional power threshold), \code{\link{adaptive_inference}} (p-values, confidence bounds and estimates after the trial),
#' \code{\link{adaptive_crp}} (the same principle for a planned group-sequential design),
#' \code{\link{gs_design}} (the information fractions and boundaries of the inverse normal test are those of a group-sequential design),
#' \code{\link{logrank_test}} for the stage-wise statistics, \code{summary()}, \code{as.data.frame()}, \code{plot()} and \code{autoplot()}.
#' @section Validation:
#' Fisher's critical values and first-stage levels reproduce Tables 6.1 and 6.2 of Wassmer and Brannath (2016) (for example
#' \eqn{\alpha = 0.05}{alpha = 0.05}, \eqn{\alpha_0 = 0.5}{alpha0 = 0.5}: \eqn{\alpha_1 = 0.0233}{alpha1 = 0.0233}, \eqn{c = 0.0087}{c = 0.0087}), the inverse normal
#' test the examples of sec. 6.2.4 (\eqn{\alpha_1 = 0.0044}{alpha1 = 0.0044}; \eqn{\alpha_1 = 0.0307}{alpha1 = 0.0307}, \eqn{u = 1.871}{u = 1.871}), and the circular function
#' Table 6.4. For \code{k > 2}: Fisher's thresholds agree with \code{rpact::getDesignFisher} (\code{equalAlpha}, \code{fullAlpha}; 3 and 4 stages, with and without
#' retention levels) to 4e-12 relative, the inverse normal boundaries with \code{rpact::getDesignInverseNormal} (O'Brien-Fleming and Pocock type, 3 to 5 stages) to 5e-8 at \code{grid = 64}
#' (8e-7 at the default grid, the quadrature error of the grid). The level condition is checked by numerical integration independent of the core (tests in \code{test-gs-adaptive.R}).
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), ch. 6. \code{sx_references("adaptive_design")}.
#'   \item Bauer and Koehne (1994). Evaluation of experiments with adaptive interim analyses. Biometrics 50:1029-1041.
#'   \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
#'   \item Lehmacher and Wassmer (1999). Adaptive sample size calculations in group sequential trials. Biometrics 55:1286-1290.
#' }
#' @seealso \code{\link{cond_error}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_inference}}, \code{\link{cp_futility}}, \code{\link{adaptive_crp}}, \code{\link{gs_design}}, \code{\link{cond_power}}
#' @examples
#' # alpha1 = 0.0233, c = 0.0087 (Table 6.1)
#' d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
#' d
#' as.data.frame(d)
#' cond_error(d, c(0.01, 0.03, 0.2, 0.6))
#' plot(d)
#' adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5, equal_levels = TRUE)
#' adaptive_design("fisher", alpha = 0.05, k = 3, futility = c(0.5, 0.5))      # three stages
#' as.data.frame(adaptive_design("inverse_normal", alpha = 0.025, k = 3, boundary = "obf"))
#' @export
adaptive_design <- function(test = c("inverse_normal", "fisher", "circular"), alpha = 0.025, futility = NULL, alpha1 = NULL,
                            equal_levels = FALSE, weight = NULL, grid = 18L, k = 2L, weights = NULL, boundary = c("obf", "pocock", "hsd", "kim_demets"),
                            boundary_par = NULL, method = c("equal_alpha", "full_alpha", "user"), cum_alpha = NULL) {
  .sx_check_args()
  cl <- match.call()
  test <- match.arg(test)
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != round(k) || k < 2 || k > 6) stop("'k' must be a whole number from 2 to 6 (the number of stages)", call. = FALSE)
  k <- as.integer(k)
  if (k > 2L) return(.ad_design_k(cl, test, k, alpha, futility, alpha1, equal_levels, weight, weights, grid, match.arg(boundary), boundary_par,
                                  match.arg(method), cum_alpha, !missing(boundary), !missing(method)))
  if (!is.null(weights) || !missing(boundary) || !is.null(boundary_par) || !missing(method) || !is.null(cum_alpha))
    stop("'weights', 'boundary', 'boundary_par', 'method' and 'cum_alpha' are used only with 'k' greater than 2", call. = FALSE)
  one <- function(x, nm) if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) stop("'", nm, "' must be one finite number", call. = FALSE)
  one(alpha, "alpha")
  if (alpha <= 0 || alpha >= 0.5) stop("'alpha' must be in (0, 0.5): a one-sided level", call. = FALSE)
  if (is.null(futility)) futility <- if (test == "circular") 0.5 else 1
  one(futility, "futility")
  if (futility <= 0 || futility > 1) stop("'futility' must be in (0, 1]", call. = FALSE)
  if (test == "circular" && futility > 0.5) stop("'futility' must be at most 0.5 for the circular conditional error function", call. = FALSE)
  if (!is.logical(equal_levels) || length(equal_levels) != 1L || is.na(equal_levels)) stop("'equal_levels' must be TRUE or FALSE", call. = FALSE)
  if (!is.null(alpha1)) { one(alpha1, "alpha1"); if (alpha1 <= 0 || alpha1 >= alpha) stop("'alpha1' must be in (0, alpha)", call. = FALSE) }
  if (!is.null(alpha1) && equal_levels) stop("'alpha1' and 'equal_levels' cannot both be given", call. = FALSE)
  if (test == "circular") {
    if (!is.null(alpha1) || equal_levels) stop("the circular conditional error function has no free first-stage level: 'alpha1' and 'equal_levels' are not available", call. = FALSE)
    if (!is.null(weight)) stop("'weight' is not used by the circular conditional error function", call. = FALSE)
    weight <- 1
  } else {
    if (is.null(weight)) weight <- if (test == "fisher") 1 else .sx_ew("sqrt", 0.5)
    one(weight, "weight")
    if (test == "fisher" && weight <= 0) stop("'weight' (the exponent of the weighted Fisher test) must be positive", call. = FALSE)
    if (test == "inverse_normal" && (weight <= 0 || weight >= 1)) stop("'weight' (the first-stage weight of the inverse normal test) must be in (0, 1)", call. = FALSE)
  }
  if (!is.numeric(grid) || length(grid) != 1L || !is.finite(grid) || grid < 6 || grid > 64 || grid != round(grid)) stop("'grid' must be a whole number from 6 to 64", call. = FALSE)
  mode <- if (!is.null(alpha1)) 0L else if (equal_levels) 2L else 1L
  lv <- .ad_levels(.ad_tests[[test]], mode, alpha, futility, if (is.null(alpha1)) 0 else alpha1, weight, as.integer(grid))
  if (is.null(lv)) stop("no adaptive design with these arguments: ", if (test == "fisher" && mode == 0L)
    "the first-stage level is below the intrinsic boundary c of the product test (it would reject at the first stage whatever the second stage), or 'futility' is too small"
    else "'futility' is too small for the test to reach 'alpha'", call. = FALSE)
  s <- list(test = test, alpha = alpha, futility = futility, alpha1 = alpha1, equal_levels = equal_levels, weight = weight, mode = mode, grid = as.integer(grid))
  SurvXAdaptiveDesign(model_call = cl, kind = test, settings = s, result = lv)
}

.ad_cumsum <- function(x) as.numeric(.sx_cumsum_rows(matrix(as.double(x), nrow = 1L)))

# Multi-stage designs (slice 4; Wassmer and Brannath 2016, sec. 6.5 (Fisher, eq. 6.19) and eq. (6.17)-(6.18) (inverse normal)). Layout and
# argument checks only: thresholds, boundaries and stage-wise errors come from the core (`sc_ad_fisher_k`, `sc_gs_bounds_spend`, `sc_gs_probs`).
.ad_k <- function(x) if (is.null(x@settings$k)) 2L else x@settings$k
.ad_need_two <- function(design, fn) {
  K <- .ad_k(design)
  if (K > 2L) stop(fn, "() is available only for two-stage designs: this design has ", K, " stages (the conditional error function of a later stage depends on all earlier p-values); ",
                   "use adaptive_design(k = 2) for the interim analysis and its inference, or as.data.frame() for the stage-wise levels of this design", call. = FALSE)
  invisible(design)
}

.ad_design_k <- function(cl, test, k, alpha, futility, alpha1, equal_levels, weight, weights, grid, boundary, boundary_par, method, cum_alpha, own_boundary, own_method) {
  one <- function(x, nm) if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) stop("'", nm, "' must be one finite number", call. = FALSE)
  one(alpha, "alpha")
  if (alpha <= 0 || alpha >= 0.5) stop("'alpha' must be in (0, 0.5): a one-sided level", call. = FALSE)
  if (test == "circular") stop("the circular conditional error function exists only for two stages: use 'k = 2'", call. = FALSE)
  if (!is.null(alpha1) || !isTRUE(!equal_levels) || !is.null(weight))
    stop("with 'k' greater than 2 the arguments 'alpha1', 'equal_levels' and 'weight' are not used: use 'method', 'cum_alpha' and 'weights'", call. = FALSE)
  if (!is.numeric(grid) || length(grid) != 1L || !is.finite(grid) || grid < 6 || grid > 64 || grid != round(grid)) stop("'grid' must be a whole number from 6 to 64", call. = FALSE)
  if (is.null(futility)) futility <- 1
  if (!is.numeric(futility) || anyNA(futility) || any(futility <= 0 | futility > 1)) stop("'futility' must be numbers in (0, 1]", call. = FALSE)
  if (length(futility) == 1L) futility <- rep(futility, k - 1L)
  if (length(futility) != k - 1L) stop("'futility' must have one value or ", k - 1L, " values (one per interim analysis)", call. = FALSE)
  if (test == "fisher") {
    if (!is.null(weights)) stop("'weights' belongs to the inverse normal test; Fisher's product test has no weights", call. = FALSE)
    if (own_boundary || !is.null(boundary_par)) stop("'boundary' and 'boundary_par' belong to the inverse normal test; Fisher's test takes 'method'", call. = FALSE)
    if (method == "user") {
      if (!is.numeric(cum_alpha) || length(cum_alpha) != k || anyNA(cum_alpha) || any(diff(c(0, cum_alpha)) < 0) || cum_alpha[k] != alpha || cum_alpha[1L] <= 0)
        stop("with method = \"user\" 'cum_alpha' must be ", k, " non-decreasing positive numbers, the last equal to 'alpha'", call. = FALSE)
    } else if (!is.null(cum_alpha)) stop("'cum_alpha' is used only with method = \"user\"", call. = FALSE)
    mode <- c(user = 0L, equal_alpha = 1L, full_alpha = 2L)[[method]]
    o <- .ad_fisher_k(k, mode, alpha, futility, cum_alpha)
    res <- list(k = k, crit = o$c, alpha_k = o$P, alpha0 = c(futility, 1), alpha1 = o$c[1L], alpha2 = NA_real_)
  } else {
    if (any(futility < 1)) stop("stopping for futility is not built for the inverse normal test with more than two stages (use 'futility = NULL'); Fisher's test accepts one retention level per interim analysis", call. = FALSE)
    if (own_method || !is.null(cum_alpha)) stop("'method' and 'cum_alpha' belong to Fisher's test; the inverse normal test takes 'boundary'", call. = FALSE)
    if (is.null(weights)) weights <- rep(.sx_ew("sqrt", .sx_ew("div", 1, k)), k)
    if (!is.numeric(weights) || length(weights) != k || anyNA(weights) || any(weights <= 0)) stop("'weights' must be ", k, " positive numbers", call. = FALSE)
    nn <- .sx_reduce("sum", .sx_ew("mul", weights, weights))
    if (abs(nn - 1) > 1e-10) stop("'weights' must satisfy sum(weights^2) = 1 (the weights are fixed before the first interim analysis)", call. = FALSE)
    frac <- c(.ad_cumsum(.sx_ew("mul", weights, weights))[-k], 1)     # the last fraction is 1, also when the sum of the squares is so only up to rounding
    fam <- .gs_families[[boundary]]
    par <- .gs_family_par(boundary, boundary_par, -4, "boundary_par")
    b <- .gs_bounds_spend(frac, .gs_spend(fam, par, alpha, frac), FALSE, as.integer(grid))
    pr <- .gs_probs(frac, rep(-Inf, k), b$upper, 0, NULL, as.integer(grid))
    res <- list(k = k, crit = b$upper, alpha_k = pr$upper, alpha0 = rep(1, k), alpha1 = .gs_scales(rep(1, 1L), b$upper[1L])$p, alpha2 = NA_real_, fraction = frac)
  }
  s <- list(test = test, alpha = alpha, futility = futility, alpha1 = NULL, equal_levels = FALSE, weight = if (test == "fisher") 1 else weights[1L], weights = weights,
            mode = NA_integer_, grid = as.integer(grid), k = k, method = if (test == "fisher") method else boundary, boundary = boundary, boundary_par = boundary_par)
  SurvXAdaptiveDesign(model_call = cl, kind = test, settings = s, result = res)
}

.ad_lines_k <- function(x) {
  s <- x@settings; r <- x@result; f <- function(v) format(.sx_signif(v, 4L))
  hd <- if (s$test == "fisher") paste0("sum of log p-values (product of the first j p-values) <= c_j; thresholds by '", s$method, "'")
        else paste0("weighted inverse normal statistic of the first j stages >= z_j; boundaries from the ", s$boundary, " spending function; weights ", paste(f(s$weights), collapse = ", "))
  c(paste0(s$k, "-stage adaptive design: ", .ad_label[[s$test]]), paste0("One-sided type I error alpha = ", f(s$alpha), "; ", hd),
    paste0("Stage ", seq_len(s$k), ": ", if (s$test == "fisher") paste0("reject if p1...pj <= ", f(r$crit)) else paste0("reject if the combined z >= ", f(r$crit)),
           if (s$test == "fisher") ifelse(r$alpha0 < 1, paste0("; retain if p_j > ", f(r$alpha0)), "") else "",
           "; error spent here ", f(r$alpha_k)))
}

.ad_lines <- function(x) {
  if (.ad_k(x) > 2L) return(.ad_lines_k(x))
  s <- x@settings; r <- x@result
  f <- function(v) format(.sx_signif(v, 4L))
  wt <- if (s$test == "inverse_normal") paste0("; weights w1 = ", f(s$weight), ", w2 = ", f(.sx_ew("sqrt", .sx_ew("complement", .sx_ew("mul", s$weight, s$weight)))))
        else if (s$test == "fisher" && s$weight != 1) paste0("; exponent w = ", f(s$weight)) else ""
  rule <- switch(s$test,
    fisher = paste0("p1 * p2", if (s$weight != 1) paste0("^", f(s$weight)) else "", " <= ", f(r$crit)),
    inverse_normal = paste0("w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2) >= ", f(r$crit)),
    circular = paste0("p2 <= A(p1) = 1 - pnorm(sqrt(", f(r$crit), "^2 - qnorm(1 - p1)^2))"))
  c(paste0("Two-stage adaptive design: ", .ad_label[[s$test]], wt),
    paste0("One-sided type I error alpha = ", f(s$alpha), "; stage-wise p-values p1 and p2"),
    paste0("Stage 1: reject H0 if p1 <= ", f(r$alpha1), if (r$alpha1 == 0) " (no early rejection)" else "", "; retain H0 if p1 > ", f(s$futility),
           if (s$futility >= 1) " (no stopping for futility)" else " (binding)", "; otherwise continue"),
    paste0("Stage 2: reject H0 if ", rule),
    if (s$test != "circular") paste0("Second-stage local level (probability under H0 that the statistic reaches its critical value): ", f(r$alpha2)))
}

S7::method(print, SurvXAdaptiveDesign) <- function(x, ...) { cat(c(.ad_lines(x), "", .method_lines(.method_keys(x))), sep = "\n"); invisible(x) }
S7::method(summary, SurvXAdaptiveDesign) <- function(object, ...) {
  cat(.ad_lines(object), sep = "\n")
  if (.ad_k(object) > 2L) { cat("\n"); print(as.data.frame(object), row.names = FALSE); return(invisible(object)) }
  s <- object@settings
  cat("\nConditional error function A(p1): probability under H0 of rejecting at the end, given the first-stage p-value\n")
  p <- unique(c(object@result$alpha1, .sx_ew("mul", .sx_seq(0, 1, 11L)[-1L], s$futility)))
  p <- p[p > 0]
  print(data.frame(p1 = p, conditional_error = cond_error(object, p)), row.names = FALSE)
  invisible(object)
}
S7::method(as.data.frame, SurvXAdaptiveDesign) <- function(x, ...) {
  s <- x@settings; r <- x@result
  if (.ad_k(x) > 2L) return(data.frame(stage = seq_len(s$k), critical_value = r$crit, alpha0 = r$alpha0, stage_error = r$alpha_k,
                                       cumulative_error = .ad_cumsum(r$alpha_k), test = s$test))
  data.frame(test = s$test, alpha = s$alpha, alpha1 = r$alpha1, alpha0 = s$futility, critical_value = r$crit, alpha2 = r$alpha2,
             weight = if (s$test == "circular") NA_real_ else s$weight)
}

#' Conditional error function of an adaptive design
#'
#' @description
#' Evaluates the conditional error function \eqn{A(p_1)}{A(p1)} of a design from \code{\link{adaptive_design}}: the probability, under
#' the null hypothesis, that the trial rejects at the end given the first-stage p-value \eqn{p_1}{p1}.
#'
#' \strong{Use it when} the second stage is redesigned after the interim analysis and the level for the second-stage p-value is needed:
#' reject if \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}.
#'
#' \strong{Use something else when} the planned test is a group-sequential design or a fixed-sample test: use \code{\link{adaptive_crp}}
#' (conditional rejection probability), which gives the same quantity for the planned test.
#'
#' @details \eqn{A(p_1) = 1}{A(p1) = 1} for \eqn{p_1 \le \alpha_1}{p1 <= alpha1}, \eqn{A(p_1) = 0}{A(p1) = 0} for \eqn{p_1 > \alpha_0}{p1 > alpha0}, and in between
#' \eqn{\min\{1, (c/p_1)^{1/w}\}}{min(1, (c/p1)^(1/w))} for the Fisher test, \eqn{1 - \Phi\{(u - w_1 z_1)/w_2\}}{1 - pnorm((u - w1 * z1)/w2)} with
#' \eqn{z_1 = \Phi^{-1}(1-p_1)}{z1 = qnorm(1 - p1)} for the inverse normal test (Wassmer and Brannath 2016, eq. 6.11 and sec. 6.3.2) and
#' \eqn{1 - \Phi(\sqrt{u^2 - z_1^2})}{1 - pnorm(sqrt(u^2 - z1^2))} for the circular function (eq. 6.10). The values are computed by the core.
#' @param design an object from \code{\link{adaptive_design}}.
#' @param p1 first-stage p-values, in [0, 1].
#' @return A numeric vector of the same length as \code{p1}.
#' @section Interpreting the result:
#' Each value is the significance level that the second-stage p-value must meet for the null hypothesis to be rejected; it is 1 when the first
#' stage already rejected and 0 when the trial stops for futility.
#' @section Messages and common problems:
#' \code{'p1' must be numbers in [0, 1]}.
#' @section Works with:
#' \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}} (uses it for the conditional power).
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), sec. 6.3. \code{sx_references("cond_error")}.
#'   \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
#' }
#' @seealso \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_crp}}
#' @examples
#' d <- adaptive_design("inverse_normal", alpha = 0.05, futility = 0.5)
#' cond_error(d, c(0.001, 0.01, 0.1, 0.4, 0.6))
#' @export
cond_error <- function(design, p1) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXAdaptiveDesign)) stop("'design' must be a design from adaptive_design()", call. = FALSE)
  .ad_need_two(design, "cond_error")
  if (!is.numeric(p1) || !length(p1) || anyNA(p1) || any(p1 < 0 | p1 > 1)) stop("'p1' must be numbers in [0, 1]", call. = FALSE)
  s <- design@settings; r <- design@result
  .ad_cef(.ad_tests[[s$test]], p1, r$alpha1, s$futility, r$crit, s$weight)
}

#' Conditional rejection probability of a group-sequential design (CRP principle)
#'
#' @description
#' Given the statistic observed at an interim analysis of a planned group-sequential design (\code{\link{gs_design}}), the probability that the
#' planned design rejects the null hypothesis at one of its later analyses, under a hazard ratio \code{hr} (default: under the null hypothesis,
#' a hazard ratio of 1, or of the margin of a non-inferiority design).
#' Under the null hypothesis this is the conditional error of the design, the level that a redesigned remainder of the trial may use
#' (Mueller and Schaefer 2001, 2004).
#'
#' \strong{Use it when} the design must be changed at an interim analysis and the type I error kept: the remainder of the trial is then tested at
#' a conditional level at most this value. With \code{hr} at the planned hazard ratio it is the conditional power of the planned design.
#'
#' \strong{Use something else when} the design was planned as an adaptive combination test (\code{\link{adaptive_design}}, \code{\link{cond_error}}),
#' or for a fixed-sample reference test (\code{\link{cond_power}}).
#'
#' @details By independent increments the remainder of the design after analysis \eqn{k} is a canonical process with information
#' \eqn{I_j - I_k} started from the observed score \eqn{z \sqrt{I_k}}{z * sqrt(I_k)}; its boundaries are \eqn{(b_j \sqrt{I_j} - z \sqrt{I_k})/\sqrt{I_j - I_k}}{(b_j * sqrt(I_j) - z * sqrt(I_k))/sqrt(I_j - I_k)}
#' and the crossing probabilities come from the recursion of \code{\link{gs_design}} (Wassmer and Brannath 2016, eq. 6.14 and sec. 6.3.3;
#' Jennison and Turnbull 2025, sec. 23.5). For a design with two analyses and no early rejection this is equation (6.13).
#' @param design an object from \code{\link{gs_design}} (spending or fixed boundary family, with or without futility, one- or two-sided; not an equivalence design
#'   or inner wedge).
#' @param z the statistic observed at analysis \code{at} (positive when the experimental group does better).
#' @param at the number of the analysis, from 1 to one less than the number of analyses. Default 1.
#' @param hr hazard ratio under which the probability is computed; default \code{NULL}: the null hypothesis, that is 1, or the
#'   \code{margin} of a non-inferiority design.
#' @return A data frame with one row: \code{analysis}, \code{z}, \code{information}, \code{reject} (probability of rejecting at a later analysis; for
#'   a two-sided design both tails), \code{futility} (probability of stopping for futility later, 0 when the design has no futility rule) and \code{hr}.
#' @section Interpreting the result:
#' Under the null hypothesis (the default) the value is the conditional type I error: the largest level at which a modified second part may test, which keeps the overall type I error at
#' the planned level in expectation over the interim data. With the planned hazard ratio it is the chance that the planned design still succeeds.
#' @section Messages and common problems:
#' \code{lies outside its continuation region}: the statistic would already have stopped the trial. \code{inner wedge} and equivalence designs are not offered.
#' @section Works with:
#' \code{\link{gs_design}}, \code{\link{cond_power}} (for a fixed-sample reference test).
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), sec. 6.3.3. \code{sx_references("adaptive_crp")}.
#'   \item Mueller and Schaefer (2001). Adapting group sequential designs. Biometrics 57:886-891.
#' }
#' @seealso \code{\link{adaptive_design}}, \code{\link{cond_power}}, \code{\link{gs_design}}
#' @examples
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3)
#' adaptive_crp(d, z = 1.2, at = 1)
#' adaptive_crp(d, z = 1.2, at = 1, hr = 0.7)
#' @export
adaptive_crp <- function(design, z, at = 1L, hr = NULL) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXGSDesign)) stop("'design' must be a design from gs_design()", call. = FALSE)
  if (!is.null(design@bounds$inner)) stop("the design has an inner wedge (or tests equivalence): the conditional rejection probability is not offered for it", call. = FALSE)
  K <- length(design@info)
  if (!is.numeric(z) || length(z) != 1L || !is.finite(z)) stop("'z' must be one finite number", call. = FALSE)
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at) || at != round(at) || at < 1 || at >= K)
    stop("'at' must be a whole number from 1 to ", K - 1L, " (the analyses before the last)", call. = FALSE)
  if (is.null(hr)) hr <- design@settings$margin
  if (!is.numeric(hr) || length(hr) != 1L || !is.finite(hr) || hr <= 0) stop("'hr' must be one positive number", call. = FALSE)
  a <- design@bounds$lower; b <- design@bounds$upper
  if (is.null(a)) a <- rep(-Inf, K)
  a[!is.finite(a)] <- -Inf; b[!is.finite(b)] <- Inf
  if (z <= a[at] || z >= b[at]) stop("'z' lies outside its continuation region at analysis ", at, ": the trial would already have stopped", call. = FALSE)
  s <- design@settings
  # theta = log(margin) - log(HR) (Jennison and Turnbull 2025, sec. 7.2)
  theta <- if (s$margin > 1) .sx_ew("sub", .sx_ew("log", s$margin), .sx_ew("log", hr)) else .sx_ew("neglog", hr)
  o <- .ad_crp_gs(design@info, a, b, as.integer(at), z, theta, as.integer(if (is.null(s$grid)) 18L else s$grid))
  two <- identical(as.numeric(s$sides), 2) && identical(s$futility, "none")
  data.frame(analysis = as.integer(at), z = z, information = design@info[at],
             reject = if (two) .sx_ew("add", o$upper, o$lower) else o$upper,
             futility = if (two || identical(s$futility, "none")) 0 else o$lower, hr = hr)
}

# ---- figures (project rule 15): rejection region in the (p1, p2) plane and the conditional error function ------------------
.ad_what <- c("region", "cef")

.ad_plot_data <- function(x, what) {
  s <- x@settings; r <- x@result
  if (what == "region") {
    p <- sort(unique(c(.sx_seq(0, s$futility, 401L), r$alpha1, s$futility)))
    list(x = p, y = cond_error(x, p))
  } else {
    lo <- if (s$futility < 1) .sx_ew("qnorm_comp", s$futility) else -3; hi <- if (r$alpha1 > 0) .sx_ew("qnorm_comp", r$alpha1) else .sx_ew("qnorm_comp", s$alpha)
    z <- .sx_seq(.sx_ew("sub", lo, 0.6), .sx_ew("add", hi, 0.6), 401L)
    p <- .gs_scales(rep(1, length(z)), z)$p
    list(x = z, y = cond_error(x, p), p = p)
  }
}

.ad_labels <- function(x, what) {
  s <- x@settings
  sub <- paste0(.ad_label[[s$test]], "; one-sided alpha = ", format(.sx_signif(s$alpha, 4L)))
  if (what == "region") list(title = "Rejection region of the adaptive design", sub = sub, xlab = "First-stage p-value p1", ylab = "Second-stage p-value p2")
  else list(title = "Conditional error function", sub = sub, xlab = "First-stage z-score, z1 = qnorm(1 - p1)", ylab = "Conditional error A(p1)")
}

.ad_plot_impl <- function(x, what = .ad_what, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  .ad_need_two(x, "plot")
  what <- match.arg(what, .ad_what)
  d <- .ad_plot_data(x, what); lb <- .sx_override(.ad_labels(x, what), title, subtitle, xlab, ylab)
  s <- x@settings; r <- x@result
  op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  .sx_canvas(list(...), d$x, d$y, type = "n", xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, ylim = c(0, 1), xlim = range(d$x), las = 1)
  .sx_mtext(lb$xlab, side = 1, line = 2.6)
  .gs_top(lb)
  if (what == "region") {
    .sx_polyg(c(d$x, rev(d$x)), c(d$y, rep(0, length(d$y))), col = "#0072B233", border = NA)
    graphics::lines(d$x, d$y, lwd = 2, col = .gs_okabe[["eff"]])
    k <- if (s$futility < 1) 1:2 else 1L                                # without a futility rule there is no level to draw
    if (s$futility < 1) graphics::abline(v = s$futility, lty = 2, lwd = 2, col = .gs_okabe[["fut"]])
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                     legend = c("Reject if (p1, p2) is below the curve", "Stop and retain H0 beyond this p1")[k],
                     col = .gs_okabe[c("eff", "fut")[k]], lty = k, lwd = 2)
  } else {
    graphics::lines(d$x, d$y, lwd = 2, col = .gs_okabe[["eff"]])
    if (r$alpha1 > 0) .sx_abline(v = .sx_ew("qnorm_comp", r$alpha1), lty = 3, col = "grey50")
    if (s$futility < 1) graphics::abline(v = .sx_ew("qnorm_comp", s$futility), lty = 2, lwd = 2, col = .gs_okabe[["fut"]])
    k <- c(TRUE, r$alpha1 > 0, s$futility < 1)                          # only the levels that the design has
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                     legend = c("Conditional error A(p1)", "Early rejection level", "Futility level")[k],
                     col = c(.gs_okabe[["eff"]], "grey50", .gs_okabe[["fut"]])[k], lty = c(1, 3, 2)[k], lwd = c(2, 1, 2)[k])
  }
  invisible(x)
}

S7::method(plot, SurvXAdaptiveDesign) <- function(
    x,
    what = .ad_what,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) .sx_plot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .ad_plot_impl(x, what = what, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))


.ad_autoplot_impl <- function(object, what = .ad_what, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  .ad_need_two(object, "autoplot")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what, .ad_what)
  d <- .ad_plot_data(object, what); lb <- .sx_override(.ad_labels(object, what), title, subtitle, xlab, ylab)
  s <- object@settings; r <- object@result
  df <- data.frame(x = d$x, y = d$y)
  vx <- if (what == "region") s$futility else .sx_ew("qnorm_comp", s$futility)
  g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))
  if (what == "region") g <- g + ggplot2::geom_area(fill = .gs_okabe[["eff"]], alpha = 0.2)
  g <- g + ggplot2::geom_line(ggplot2::aes(colour = "curve", linetype = "curve"), linewidth = 0.9) +
    (if (s$futility < 1) ggplot2::geom_vline(ggplot2::aes(xintercept = vx, colour = "futility", linetype = "futility"), linewidth = 0.9)) +
    ggplot2::scale_colour_manual(values = c(curve = .gs_okabe[["eff"]], futility = .gs_okabe[["fut"]]), name = NULL,
                                 labels = c(curve = if (what == "region") "Reject if (p1, p2) is below the curve" else "Conditional error A(p1)", futility = "Futility level")) +
    ggplot2::scale_linetype_manual(values = c(curve = 1, futility = 2), name = NULL,
                                   labels = c(curve = if (what == "region") "Reject if (p1, p2) is below the curve" else "Conditional error A(p1)", futility = "Futility level")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "\n")) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top")
  g
}

S7::method(autoplot, SurvXAdaptiveDesign) <- function(
    object,
    what = .ad_what,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .ad_autoplot_impl(object, what = what, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
}


# ---- slice 2: interim analysis of a two-stage adaptive design: conditional power and re-assessment of the second stage (W&B ch. 7) ----
# Layout only: every number comes from `sc_ad_*` (conditional error function, conditional power, re-assessed information) and the elementwise core.

# scale of the stage-wise information: events of a log-rank test (information events * q * (1 - q), q = ratio / (1 + ratio)) or information as such
.ad_scale <- function(info1, events1, info2, events2, info2_min, events2_min, info2_max, events2_max, hr, theta, ratio) {
  ev <- !is.null(events1) || !is.null(events2) || !is.null(events2_min) || !is.null(events2_max) || !is.null(hr)
  inf <- !is.null(info1) || !is.null(info2) || !is.null(info2_min) || !is.null(info2_max) || !is.null(theta)
  if (ev && inf) stop("give the information scale ('info1', 'info2', 'info2_min', 'info2_max', 'theta') or the log-rank scale ('events1', 'events2', 'events2_min', 'events2_max', 'hr'), not both", call. = FALSE)
  if (!is.null(hr) && !is.null(theta)) stop("'hr' and 'theta' cannot both be given", call. = FALSE)
  if (!ev && !inf) stop("give 'info2' (information) or 'events2' (log-rank events) for the second stage", call. = FALSE)
  q <- NULL
  .pw_check_vec(ratio, "ratio"); if (length(ratio) != 1L) stop("'ratio' must be one number", call. = FALSE)
  if (ev) {
    q <- .sx_ew("div", ratio, .sx_ew("add", ratio, 1))
    to <- function(x, nm) if (is.null(x)) NULL else { .pw_check_vec(x, nm); .gs_info_events(as.double(x), q, 1L) }
    out <- list(info1 = to(events1, "events1"), info2 = to(events2, "events2"), min2 = to(events2_min, "events2_min"), max2 = to(events2_max, "events2_max"))
    out$theta <- if (is.null(hr)) NULL else { .pw_check_vec(hr, "hr"); .sx_ew("neglog", as.double(hr)) }
  } else {
    to <- function(x, nm) if (is.null(x)) NULL else { .pw_check_vec(x, nm); as.double(x) }
    out <- list(info1 = to(info1, "info1"), info2 = to(info2, "info2"), min2 = to(info2_min, "info2_min"), max2 = to(info2_max, "info2_max"))
    out$theta <- if (is.null(theta)) NULL else { if (!is.numeric(theta) || !length(theta) || anyNA(theta) || any(!is.finite(theta))) stop("'theta' must be finite numbers", call. = FALSE); as.double(theta) }
  }
  if (is.null(out$info2)) stop("give ", if (ev) "'events2'" else "'info2'", " (the second-stage ", if (ev) "events" else "information", ")", call. = FALSE)
  if (!is.null(out$info1) && length(out$info1) != 1L) stop(if (ev) "'events1': the first-stage events" else "'info1': the first-stage information", " must be one number", call. = FALSE)
  out$events <- ev; out$q <- q
  out
}

.ad_hr <- function(theta) .sx_ew("exp", .sx_ew("neg", theta))

#' Interim analysis of a two-stage adaptive design: conditional power and re-assessment of the second stage
#'
#' @description
#' Given the first-stage p-value of a design from \code{\link{adaptive_design}}: the decision at the interim analysis, the conditional error
#' \eqn{A(p_1)}{A(p1)} that the second stage must meet, the conditional power of the second stage at chosen effect sizes, and the second-stage
#' information (number of events) needed to reach a target conditional power.
#'
#' \strong{Use it when} an adaptive design is running and the interim analysis decides whether and how to continue: stop, or change the
#' size of the second stage on the basis of the conditional power, with the type I error kept.
#'
#' \strong{Use something else when} the trial is a planned group-sequential design with a fixed-sample reference test (\code{\link{cond_power}}),
#' or the planned group-sequential design itself is changed (\code{\link{adaptive_crp}}).
#'
#' @details With \eqn{Z_k = \Phi^{-1}(1-p_k)}{Z_k = qnorm(1 - p_k)} and \eqn{Z_2 \sim N(\theta\sqrt{I_2}, 1)}{Z_2 ~ N(theta * sqrt(I2), 1)} the second stage rejects
#' when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}, so that the conditional power is
#' \deqn{CP_\theta = 1 - \Phi\{\Phi^{-1}(1 - A(p_1)) - \theta\sqrt{I_2}\}}{CP = 1 - pnorm(qnorm(1 - A(p1)) - theta * sqrt(I2))}
#' (Wassmer and Brannath 2016, eq. 7.2; for Fisher's product test and the inverse normal test the explicit forms of sec. 7.1.2 follow from
#' \code{A}). The second-stage information that reaches the conditional power \code{cp} at the effect \eqn{\theta}{theta} is
#' \deqn{I_2 = \{(\Phi^{-1}(cp) + \Phi^{-1}(1 - A(p_1)))/\theta\}^2}{I2 = ((qnorm(cp) + qnorm(1 - A(p1))) / theta)^2}
#' (eq. 7.4, the sample size formula of the z-test with the level replaced by the conditional error), bounded below and above
#' (\code{info2_min}, \code{info2_max} or \code{events2_min}, \code{events2_max}; eq. 7.6). The effect is the minimal relevant or planned effect
#' (\code{theta} or \code{hr}; sec. 7.4.1) and, when the first-stage information is given, the interim estimate
#' \eqn{\hat\theta_1^+ = \max(Z_1/\sqrt{I_1}, 0)}{max(z1 / sqrt(I1), 0)} (sec. 7.4.2). For a log-rank test the information is
#' \eqn{d\,r/(1+r)^2}{d * r / (1 + r)^2} for \code{d} events and allocation ratio \code{r}, the effect is \eqn{\theta = -\log(hr)}{theta = -log(hr)}, and
#' formulas 7.1-7.4 hold asymptotically (sec. 7.1.1, 9.1). The conditional power at the futility level of the design (\code{cp_at_futility}) is the
#' threshold of conditional power that the binding futility rule implies (sec. 7.2). The bounds are not defaults: the second stage is not
#' enlarged beyond the largest information that the trial can afford, and a small interim estimate would otherwise ask for a very large second stage
#' (sec. 7.4.2).
#'
#' @param design an object from \code{\link{adaptive_design}}.
#' @param p1,z1 the first-stage one-sided p-value (in (0, 1)) or the first-stage statistic \eqn{\Phi^{-1}(1-p_1)}{qnorm(1 - p1)}; one of them. For a log-rank
#'   test \code{z1} is positive when the experimental group does better.
#' @param info1,events1 first-stage information, or first-stage events of a log-rank test. Needed for the interim estimate of the effect.
#' @param info2,events2 second-stage information or events (one or several values) at which the conditional power is computed.
#' @param hr,theta the effect used for the conditional power: a hazard ratio (log-rank scale; \eqn{\theta = -\log hr}{theta = -log(hr)}) or the drift
#'   \eqn{\theta}{theta} per unit of information (information scale). One or several values; optional when the first-stage information is given
#'   (the interim estimate is then used).
#' @param cp target conditional power in (0, 1) for the re-assessment of the second-stage information, or \code{NULL} (default) for none.
#' @param info2_min,info2_max,events2_min,events2_max bounds of the re-assessed second-stage information or events. The upper bound is required with \code{cp};
#'   the lower bound defaults to 0.
#' @param ratio allocation ratio (experimental to control) of the log-rank test; default 1. No effect on the information scale.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXAdaptiveAnalysis}. \code{as.data.frame()} gives one row per effect size and second-stage size:
#'   \code{scenario} (\code{"given"} or \code{"estimate"}), \code{theta}, \code{hr} (log-rank scale), \code{information2} (and \code{events2}),
#'   \code{conditional_power}, and with \code{cp}: \code{information2_reassessed} (and \code{events2_reassessed}), \code{conditional_power_reassessed}.
#'   \code{summary()} adds the interim decision, the conditional error and the conditional power at the futility level.
#' @section Interpreting the result:
#' The interim decision is \code{reject}, \code{stop (retain)} or \code{continue}. If the trial continues, the second stage is analysed with its own
#' p-value \eqn{p_2}{p2}, and the null hypothesis is rejected when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}, whatever the size of the second stage that was chosen
#' using the interim data. The conditional power is the chance of that rejection if the true effect is the chosen one; it rises with the second-stage
#' information and with the effect. The re-assessed information is the smallest second stage (within the bounds) that has that chance. A value at the
#' upper bound means that the target is not reached within the bounds (the achieved power is in \code{conditional_power_reassessed}); a value at the
#' lower bound means that the target is already reached with less. The interim estimate is noisy: when it is near zero the formula asks for the
#' upper bound, so the choice of the bound decides the outcome.
#' @section Assumptions and how to check them:
#' The two stage-wise p-values come from independent data (for survival data from the independent increments of the log-rank statistic) and the
#' rule that determines the second stage may depend on the first-stage data in any way. The conditional power formulas assume a normal statistic with
#' known information; with estimated nuisance parameters or few events they are approximate (sec. 7.3). The information of the second stage cannot
#' be fixed again after the second-stage data are seen.
#' @section Messages and common problems:
#' \code{give 'info2' ... or 'events2'}: the second-stage size is needed. \code{give the information scale ... or the log-rank scale ..., not both}: the
#' two scales were mixed. \code{'info2_max' is required with 'cp'}: the target needs an upper bound. \code{the interim estimate needs 'info1' or 'events1'}: no
#' effect was given and no first-stage information. \code{the design stops at the first stage}: the re-assessment does not apply (reported as NaN).
#' @section Works with:
#' \code{\link{adaptive_design}}, \code{\link{cond_error}}, \code{\link{cp_futility}}, \code{\link{adaptive_inference}} (the inference after the second stage),
#' \code{\link{logrank_test}} (the first-stage statistic), \code{summary()}, \code{as.data.frame()}, \code{plot()} and \code{autoplot()} (the conditional power
#' against the second-stage size, one curve per effect, with the planned and the re-assessed sizes marked; the arguments \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}
#' replace (a string) or remove (\code{NULL}) the texts, and \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer; stops with a message when the trial does not continue).
#' @section Validation:
#' The conditional power agrees with \pkg{rpact} (\code{getConditionalPower} for the inverse normal and Fisher tests) and, for a fixed sample size, with \pkg{gsDesign}; the
#' re-assessed information reproduces the target conditional power exactly (tests in \code{test-gs-adaptive.R}); the conditional power is also checked by
#' simulation of the second stage.
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), ch. 7. \code{sx_references("adaptive_analysis")}.
#'   \item Cui, Hung and Wang (1999). Modification of sample size in group sequential clinical trials. Biometrics 55:853-857.
#'   \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
#' }
#' @seealso \code{\link{adaptive_design}}, \code{\link{adaptive_inference}}, \code{\link{cond_error}}, \code{\link{cp_futility}}, \code{\link{cond_power}}
#' @examples
#' d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
#' # interim: p1 = 0.10 after 60 events; plan 60 more events; hazard ratio 0.7 is the minimal relevant
#' # effect
#' a <- adaptive_analysis(d, p1 = 0.10, events1 = 60, events2 = 60, hr = 0.7)
#' a
#' as.data.frame(a)
#' # events needed for 80 percent conditional power, between 30 and 240 events
#' adaptive_analysis(d, p1 = 0.10, events1 = 60, events2 = 60, hr = 0.7, cp = 0.8, events2_min = 30,
#'   events2_max = 240)
#' @export
adaptive_analysis <- function(design, p1 = NULL, z1 = NULL, info1 = NULL, events1 = NULL, info2 = NULL, events2 = NULL, hr = NULL, theta = NULL,
                              cp = NULL, info2_min = NULL, info2_max = NULL, events2_min = NULL, events2_max = NULL, ratio = 1) {
  .sx_check_args()
  cl <- match.call()
  if (!S7::S7_inherits(design, SurvXAdaptiveDesign)) stop("'design' must be a design from adaptive_design()", call. = FALSE)
  .ad_need_two(design, "adaptive_analysis")
  if (is.null(p1) == is.null(z1)) stop("give one of 'p1' and 'z1' (the first-stage p-value or statistic)", call. = FALSE)
  if (!is.null(p1)) {
    if (!is.numeric(p1) || length(p1) != 1L || !is.finite(p1) || p1 <= 0 || p1 >= 1) stop("'p1' must be one number in (0, 1)", call. = FALSE)
    z1 <- .sx_ew("qnorm_comp", p1)
  } else {
    if (!is.numeric(z1) || length(z1) != 1L || !is.finite(z1)) stop("'z1' must be one finite number", call. = FALSE)
    p1 <- .gs_scales(1, z1)$p
  }
  sc <- .ad_scale(info1, events1, info2, events2, info2_min, events2_min, info2_max, events2_max, hr, theta, ratio)
  if (!is.null(cp)) {
    if (!is.numeric(cp) || length(cp) != 1L || !is.finite(cp) || cp <= 0 || cp >= 1) stop("'cp' must be one number in (0, 1)", call. = FALSE)
    if (is.null(sc$max2)) stop("'", if (sc$events) "events2_max" else "info2_max", "' is required with 'cp': the second stage needs an upper bound", call. = FALSE)
    if (is.null(sc$min2)) sc$min2 <- 0
    if (length(sc$min2) != 1L || length(sc$max2) != 1L) stop(if (sc$events) "'events2_min' and 'events2_max'" else "'info2_min' and 'info2_max'", " must be single numbers, the bounds of the second stage", call. = FALSE)
    if (sc$max2 < sc$min2) stop(if (sc$events) "'events2_max' is below 'events2_min'" else "'info2_max' is below 'info2_min'", call. = FALSE)
  } else if (!is.null(sc$min2) || !is.null(sc$max2)) stop(if (sc$events) "'events2_min' and 'events2_max'" else "'info2_min' and 'info2_max'", " are used only with 'cp'", call. = FALSE)
  if (is.null(sc$theta) && is.null(sc$info1)) stop("the interim estimate needs '", if (sc$events) "events1" else "info1", "': give it or give '", if (sc$events) "hr" else "theta", "'", call. = FALSE)
  s <- design@settings; r <- design@result
  A <- cond_error(design, p1)
  decision <- if (.sx_cmp("le", p1, r$alpha1)) "reject" else if (.sx_cmp("gt", p1, s$futility)) "stop (retain)" else "continue"
  A0 <- if (s$futility < 1) cond_error(design, s$futility) else NA_real_
  th <- c(sc$theta, if (!is.null(sc$info1)) .sx_ew("pmax", .sx_ew("div", z1, .sx_ew("sqrt", sc$info1)), 0))
  nm <- c(rep("given", length(sc$theta)), if (!is.null(sc$info1)) "estimate")
  g <- expand.grid(i = seq_along(th), j = seq_along(sc$info2))
  tt <- th[g$i]; i2 <- sc$info2[g$j]
  out <- data.frame(scenario = nm[g$i], theta = tt)
  if (sc$events) out$hr <- .ad_hr(tt)
  out$information2 <- i2
  if (sc$events) out$events2 <- .gs_info_events(i2, sc$q, 0L)
  out$conditional_power <- .ad_condpower(rep(A, nrow(g)), tt, i2)
  if (!is.null(cp)) {
    ra <- .ad_reassess(rep(A, length(th)), th, cp, sc$min2, sc$max2)
    k <- match(g$i, seq_along(th))
    out$information2_reassessed <- ra$info[k]
    if (sc$events) out$events2_reassessed <- .gs_info_events(ra$info[k], sc$q, 0L)
    out$conditional_power_reassessed <- ra$achieved[k]
  }
  cpf <- if (is.na(A0)) rep(NA_real_, nrow(g)) else .ad_condpower(rep(A0, nrow(g)), tt, i2)
  out$cp_at_futility <- cpf
  SurvXAdaptiveAnalysis(model_call = cl, design = design,
    settings = list(p1 = p1, z1 = z1, info1 = sc$info1, events = sc$events, q = sc$q, ratio = ratio, cp = cp, min2 = sc$min2, max2 = sc$max2),
    result = list(decision = decision, conditional_error = A, conditional_error_futility = A0, table = out))
}

.aa_lines <- function(x) {
  s <- x@settings; r <- x@result; f <- function(v) format(.sx_signif(v, 4L))
  d <- x@design@settings
  c(paste0("Interim analysis of a two-stage adaptive design (", .ad_label[[d$test]], ")"),
    paste0("First stage: p1 = ", f(s$p1), " (z1 = ", f(s$z1), "); decision: ", r$decision),
    paste0("Conditional error A(p1) = ", f(r$conditional_error), if (r$decision == "continue") ": reject if the second-stage p-value is at most this" else ""),
    if (!is.na(r$conditional_error_futility)) paste0("Futility level ", f(d$futility), " corresponds to conditional error ", f(r$conditional_error_futility)))
}
S7::method(print, SurvXAdaptiveAnalysis) <- function(x, ...) {
  cat(.aa_lines(x), sep = "\n")
  tb <- x@result$table
  cat("\nConditional power of the second stage\n")
  print(as.data.frame(lapply(tb, function(v) if (is.numeric(v)) .sx_signif(v, 4L) else v)), row.names = FALSE)
  cat(c("", .method_lines(.method_keys(x))), sep = "\n")
  invisible(x)
}
S7::method(summary, SurvXAdaptiveAnalysis) <- function(object, ...) { print(object); invisible(object) }
S7::method(as.data.frame, SurvXAdaptiveAnalysis) <- function(x, ...) x@result$table

#' Futility level that corresponds to a conditional power threshold
#'
#' @description
#' The first-stage p-value at which the conditional power of the second stage equals \code{cp0}, for a design from \code{\link{adaptive_design}},
#' an effect size and a second-stage size. Stopping when the conditional power is below \code{cp0} is the same as stopping when the first-stage
#' p-value exceeds this value, so the value can be given as \code{futility} when the design is built.
#'
#' \strong{Use it when} the stopping rule at the interim analysis is stated as a conditional power threshold but the design needs a p-value
#' level (Wassmer and Brannath 2016, sec. 7.2).
#'
#' \strong{Use something else when} only the conditional power at an observed p-value is wanted (\code{\link{adaptive_analysis}}).
#'
#' @details The conditional error \eqn{A = \Phi\{\Phi^{-1}(cp_0) - \theta\sqrt{I_2}\}}{A = pnorm(qnorm(cp0) - theta * sqrt(I2))} gives
#' \eqn{\alpha_0 = A^{-1}(A)}{alpha0 = A^(-1)(A)} through the conditional error function of the design (eq. 7.2 solved for
#' \eqn{A(\alpha_0)}{A(alpha0)}; the inverse of the conditional error function is explicit for the three tests). The inverse of Fisher's
#' product test and of the inverse normal test does not depend on the futility level when the critical value is that of the test without early
#' rejection (the default of \code{adaptive_design}); for the circular function it depends on the first-stage level of the design, so the value belongs
#' to the design given and the design has to be rebuilt with it.
#'
#' @param design an object from \code{\link{adaptive_design}}.
#' @param cp0 conditional power threshold(s), in (0, 1).
#' @param hr,theta,info2,events2,ratio the effect size and the second-stage size, as in \code{\link{adaptive_analysis}} (log-rank scale: \code{hr},
#'   \code{events2}, \code{ratio}; information scale: \code{theta}, \code{info2}; \code{ratio} then has no effect).
#' @return A data frame with \code{cp0}, \code{theta} (and \code{hr}), \code{information2} (and \code{events2}), the conditional error
#'   \code{conditional_error}, the first-stage level \code{p1} and its statistic \code{z1}, and \code{design_futility}, the level of the design given.
#'   \code{p1} is \code{NA} when the conditional error function of the design has no such value (below the first-stage level, or above one half for the circular function).
#' @section Interpreting the result:
#' Stopping the trial when \eqn{p_1}{p1} exceeds \code{p1} stops it when the conditional power at the stated effect and second-stage size is below \code{cp0}.
#' If \code{p1} differs from \code{design_futility} the design stops at a different conditional power than \code{cp0}; build the design with \code{futility = p1}.
#' A large \code{cp0} with a small effect gives a low level: the trial stops early.
#' @section Assumptions and how to check them:
#' As for \code{\link{adaptive_analysis}}: normal statistics, independent stages, the effect and the second-stage size given are those of the
#' conditional power.
#' @section Messages and common problems:
#' \code{'cp0' must be numbers in (0, 1)}. A value \code{NA} in \code{p1} means that no first-stage p-value of the continuation region has that
#' conditional error.
#' @section Works with:
#' \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{cond_error}}.
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), sec. 7.2. \code{sx_references("cp_futility")}.
#'   \item Lan, Simon and Halperin (1982). Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219.
#' }
#' @seealso \code{\link{adaptive_analysis}}, \code{\link{adaptive_design}}, \code{\link{cond_power}}
#' @examples
#' d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
#' cp_futility(d, cp0 = c(0.1, 0.2, 0.3), hr = 0.7, events2 = 80)
#' @export
cp_futility <- function(design, cp0, hr = NULL, theta = NULL, info2 = NULL, events2 = NULL, ratio = 1) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXAdaptiveDesign)) stop("'design' must be a design from adaptive_design()", call. = FALSE)
  .ad_need_two(design, "cp_futility")
  if (!is.numeric(cp0) || !length(cp0) || anyNA(cp0) || any(cp0 <= 0 | cp0 >= 1)) stop("'cp0' must be numbers in (0, 1)", call. = FALSE)
  sc <- .ad_scale(NULL, NULL, info2, events2, NULL, NULL, NULL, NULL, hr, theta, ratio)
  if (is.null(sc$theta)) stop("give the effect: '", if (sc$events) "hr" else "theta", "'", call. = FALSE)
  g <- expand.grid(i = seq_along(cp0), j = seq_along(sc$theta), k = seq_along(sc$info2))
  s <- design@settings; r <- design@result
  tt <- sc$theta[g$j]; i2 <- sc$info2[g$k]
  o <- .ad_cef_inv(.ad_tests[[s$test]], cp0[g$i], tt, i2, r$alpha1, s$futility, r$crit, s$weight)
  p1 <- o$p1
  p1[is.nan(p1)] <- NA_real_
  p1[!is.na(p1) & (p1 < r$alpha1 | p1 > 1)] <- NA_real_
  out <- data.frame(cp0 = cp0[g$i], theta = tt)
  if (sc$events) out$hr <- .ad_hr(tt)
  out$information2 <- i2
  if (sc$events) out$events2 <- .gs_info_events(i2, sc$q, 0L)
  out$conditional_error <- o$a
  out$p1 <- p1
  out$z1 <- ifelse(is.na(p1), NA_real_, .sx_ew("qnorm_comp", ifelse(is.na(p1), 0.5, p1)))
  out$design_futility <- s$futility
  out
}

# ---- slice 3: final inference after a two-stage adaptive design: overall and repeated p-values, confidence bounds, point estimates (W&B ch. 8) ----
# Layout only: every number comes from `sc_ad_pvalue`, `sc_ad_bound` and `sc_ad_estimates` of the core.

# Final inference of a multi-stage inverse normal design (slice 4, step d). The combined statistic of the first j stages is a group-sequential z statistic
# with information fractions cumsum(w^2) (W&B eq. 6.17-6.18), so the stage-wise ordering of Brannath, Posch and Bauer (2002; W&B sec. 8.1.1, 8.4) gives the overall
# p-value, the maximum likelihood and median unbiased estimates and the confidence interval of J&T 2025, sec. 9.4-9.6 (core `sc_gs_stagewise`).
# Extension to adaptive sample sizes: the weights are fixed in advance, so the stage-wise p-values are independent uniform whatever the adaptation (W&B sec. 8.1.1).
.ad_inference_k <- function(design, p, level) {
  s <- design@settings; r <- design@result; K <- s$k
  if (s$test != "inverse_normal") stop("adaptive_inference() for a design with ", K, " stages is built for the inverse normal test only: the overall p-value of a multi-stage Fisher test has no stage-wise ordering in the source (Wassmer and Brannath 2016, sec. 8.4 states the general multi-stage case as open); use a two-stage Fisher design or the inverse normal test", call. = FALSE)
  if (is.null(p) || !is.numeric(p) || length(p) < 1L || length(p) > K || anyNA(p) || any(p <= 0 | p >= 1))
    stop("'p' must be the stage-wise p-values observed up to the stopping stage: 1 to ", K, " numbers in (0, 1)", call. = FALSE)
  if (is.null(level)) level <- 0.95
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop("'level' must be one number in (0, 1)", call. = FALSE)
  t <- length(p); frac <- r$fraction; w <- s$weights
  zs <- .sx_ew("qnorm_comp", p)                                   # qnorm(1 - p_j)
  num <- .ad_cumsum(.sx_ew("mul", w[seq_len(t)], zs))
  zc <- .sx_ew("div", num, .sx_ew("sqrt", frac[seq_len(t)]))        # combined statistic of the first j stages
  if (t > 1L && any(zc[seq_len(t - 1L)] >= r$crit[seq_len(t - 1L)])) stop("the trial would have stopped with rejection at an earlier stage (combined statistic ", paste(format(.sx_signif(zc[seq_len(t - 1L)], 4L)), collapse = ", "), " against the boundaries ", paste(format(.sx_signif(r$crit[seq_len(t - 1L)], 4L)), collapse = ", "), "): give the p-values up to the stopping stage", call. = FALSE)
  o <- .gs_stagewise(frac[seq_len(t)], rep(-Inf, t), r$crit[seq_len(t)], zc[t], level, as.integer(s$grid))
  data.frame(stage = t, combined_z = zc[t], boundary = r$crit[t], decision = if (zc[t] >= r$crit[t]) "reject" else "retain", p_overall = unname(o["p_upper"]),
             estimate_mle = unname(o["mle"]), estimate_mue = unname(o["mue"]), ci_lo = unname(o["ci_lo"]), ci_hi = unname(o["ci_hi"]), level = level)
}

#' Final inference after a two-stage adaptive design: p-values, lower confidence bounds and point estimates
#'
#' @description
#' For the outcome of a trial planned with \code{\link{adaptive_design}}: the overall p-value of the stage-wise ordering and the repeated
#' p-value, the exact and the repeated lower confidence bound of the effect, and the point estimates (median unbiased, adaptively weighted,
#' fixed weighted and overall maximum likelihood), each valid whatever rule changed the second stage after the interim analysis.
#'
#' \strong{Use it when} an adaptive trial has ended (or the interim result is to be reported) and the usual p-value, confidence interval and
#' estimate, which ignore the stopping rule and the data-driven second stage, would be wrong.
#'
#' \strong{Use something else when} the trial was a planned group-sequential design whose size did not change (\code{\link{gs_monitor}} and
#' \code{\link{gs_rci}}, the stage-wise p-value, bounds and repeated intervals of such a design; the exact quantities of the inverse normal
#' test coincide with them when the weights are the planned information fractions and the sizes are as planned, sec. 8.1.1), or when only the decision and the conditional power at an interim
#' analysis are wanted (\code{\link{adaptive_analysis}}).
#'
#' @details Let \eqn{p_1}{p1} and \eqn{p_2}{p2} be the one-sided stage-wise p-values and \eqn{C(p_1, p_2)}{C(p1, p2)} the combination function of
#' the design. The \emph{overall p-value} of the stage-wise ordering is \eqn{p_1}{p1} if the first stage stopped the trial and otherwise the
#' probability under the null hypothesis of a first-stage continuation with \eqn{C}{C} as small as observed, \eqn{\alpha_1 + P(\alpha_1 < P_1 \le
#' \alpha_0, C(P_1, P_2) \le C(p_1, p_2))}{alpha1 + P(alpha1 < P1 <= alpha0, C(P1, P2) <= C(p1, p2))} (Wassmer and Brannath 2016, eq. 8.1; closed form
#' for Fisher's test, eq. 8.2; for the inverse normal test it is the level of the combination test with the observed statistic as critical value,
#' sec. 8.1.1). It is exact when the trial follows the stopping rule of the design and is at most the level of the design exactly when the test rejects. The
#' \emph{repeated p-value} is the smallest level \eqn{\gamma}{gamma} at which the test of level \eqn{\gamma}{gamma} of the same family rejects the observed
#' outcome (eq. 8.3-8.4); it can be reported at either stage whatever the reason for stopping, and is conservative. The family of levels is the one
#' that keeps the ratios \eqn{\alpha_1/\alpha}{alpha1 / alpha} and \eqn{\alpha_0/\alpha}{alpha0 / alpha} of the design (for Fisher's test with the
#' first-stage level equal to the intrinsic boundary the family of eq. 8.5) and takes the critical value from the level condition; the book states that the family is
#' not unique, so that this choice is an extension of the method (the repeated quantities are valid for any increasing family) and the repeated
#' values can differ slightly from those of a different family.
#'
#' With estimates \eqn{\hat\theta_k}{est_k} and standard errors \eqn{se_k}{se_k} of the effect from the two independent stages (positive = benefit),
#' the stage-wise p-values are \eqn{p_{k,i} = 1 - \Phi((\hat\theta_k - \theta_i)/se_k)}{p_ki = 1 - pnorm((est_k - theta_i) / se_k)} for the null value
#' \eqn{\theta_i}{theta_i}. The \emph{exact lower bound} at confidence level \eqn{1-\gamma}{1 - gamma} is the \eqn{\theta_i}{theta_i} at which the
#' overall p-value of the shifted outcome equals \eqn{\gamma}{gamma} (sec. 8.2.1, eq. 8.7-8.8); it requires that the trial followed the stopping rule of the design. The
#' \emph{repeated lower bound} applies the level-\eqn{\gamma}{gamma} test of the family to every \eqn{\theta_i}{theta_i} (sec. 8.2.2, explicit for the
#' inverse normal test, eq. 8.10) and can be reported at any stage. The \emph{median unbiased estimate} is the exact lower bound at confidence level 0.5
#' (sec. 8.3.3); the \emph{adaptively weighted estimate} is \eqn{(w_1\hat\theta_1/se_1 + w_2\hat\theta_2/se_2)/(w_1/se_1 + w_2/se_2)}{(w1 est1 / se1 + w2 est2 / se2) / (w1 / se1 + w2 / se2)}
#' (eq. 8.14); the \emph{fixed weighted estimate} is \eqn{\rho\hat\theta_1 + (1-\rho)\hat\theta_2}{rho est1 + (1 - rho) est2} with a weight fixed before the data (sec. 8.3.2); the
#' \emph{overall maximum likelihood estimate} weights the stages by their information \eqn{1/se_k^2}{1 / se_k^2} (sec. 8.3.1). For survival data take
#' \eqn{\hat\theta_k = -\log\widehat{hr}_k}{est_k = -log(hr_k)} with \eqn{se_k \approx 2/\sqrt{d_k}}{se_k = 2 / sqrt(d_k)} for \eqn{d_k}{d_k} events of the stage and equal allocation (the
#' stage-wise statistics of independent increments, sec. 9.1).
#'
#' @param design an object from \code{\link{adaptive_design}} with the test \code{"inverse_normal"} or \code{"fisher"}.
#' @param p1,p2 the one-sided stage-wise p-values (in (0, 1)); \code{p2} is \code{NULL} (or \code{NA}) while the second stage is missing. Use these (alone) for the
#'   p-values; or use the estimates below. Vectors give one row per trial; every other argument has one value for all trials or one for each.
#' @param est1,se1,est2,se2 the stage-wise estimates of the effect (positive = benefit) and their standard errors. The stage-wise p-values are
#'   \eqn{1 - \Phi(est_k/se_k)}{1 - pnorm(est_k / se_k)} for the null value 0; with them the confidence bounds and the estimates are computed. Not together with \code{p1}, \code{p2}.
#' @param p design with more than two stages (inverse normal test only): the stage-wise p-values observed up to the stopping stage (1 to \code{k} numbers in (0, 1)); the arguments of a two-stage design are then refused, as \code{p} is for a two-stage design. The result is one row: stage, combined z, boundary, decision, the overall p-value, maximum likelihood and median unbiased estimates and the confidence interval (as \code{\link{gs_monitor}}, on the scale of a statistic with information 1 at the last planned stage) at \code{level} (default 0.95).
#' @param level confidence level of the lower bounds; default \code{1 - alpha} of the design (so that a bound above 0 means that the test rejects); with \code{p} the level of the two-sided equal-tailed interval, default 0.95.
#' @param w1 first-stage weight of the adaptively weighted estimate; default the weight of the design (inverse normal test) or \code{sqrt(1/2)} (Fisher's test). With estimates only.
#' @param rho first-stage weight of the fixed weighted estimate, fixed before the data; default \code{w1^2} (the planned information fraction). With estimates only.
#' @return A data frame with one row per trial: \code{stage} (the stage at which the design decides: 1, 2, or \code{NA} while the second stage is missing),
#'   \code{decision} (\code{"reject"}, \code{"retain"} or \code{"continue"}), \code{p_value} (stage-wise ordering), \code{p_repeated}, and with estimates
#'   \code{lower_bound} (exact), \code{lower_bound_repeated}, \code{estimate_median_unbiased}, \code{estimate_adaptive}, \code{estimate_fixed} and
#'   \code{estimate_ml}. The confidence level is the attribute \code{level}. \code{NA} marks a quantity that does not exist for the outcome (for example the
#'   exact bound or the p-value while the trial must continue).
#' @section Interpreting the result:
#' Reject the null hypothesis when \code{p_value} is at most \code{alpha} of the design; this is the same as the decision of the combination test and the same as a
#' positive exact lower bound at the default level. The repeated p-value and bound are never smaller (larger bound: never larger) than the exact ones
#' when the trial followed the design, and are the only ones that may be reported if the trial was stopped, continued or changed for a reason that is not in
#' the design. When the first stage stops the trial the p-value is \code{p1}, the exact bound is the ordinary one-sided bound of the first stage and the
#' median unbiased estimate is the first-stage estimate. The median unbiased and the adaptively weighted estimates are the recommended estimates after an adaptive
#' design (sec. 8.3.5); the overall maximum likelihood estimate can be biased when the second stage depends on the interim result.
#' @section Assumptions and how to check them:
#' The stage-wise p-values come from independent data (for survival data from the independent increments of the log-rank statistic) and are uniform under the null
#' hypothesis; the second stage may depend on the first-stage data in any way. The exact bound and the exact p-value require that the trial was continued or stopped at
#' the first stage as the design says (\code{p1 <= alpha1} or \code{p1 > alpha0}); the repeated ones do not. The bounds assume normal estimates with known standard errors
#' that are independent of the stage-wise p-values (approximately true in large samples); for small samples the coverage is approximate (sec. 8.2.1).
#' @section Messages and common problems:
#' \code{belongs to a design with two stages} or \code{belongs to a design with more than two stages}: the data arguments of the other kind of design were given.
#' \code{must have one value, or one for each}: the lengths of the arguments differ. \code{belong to the point estimates}: \code{w1} or \code{rho} was given with p-values.
#' \code{is built for the inverse normal test only}: a multi-stage Fisher design has no stage-wise ordering in the source (sec. 8.4 of the book states the general case as open). \code{would have stopped with rejection at an earlier stage}: the p-values given contradict the stopping rule. \code{give the p-values ('p1', 'p2') or the estimates ...}: one of the two ways of giving the data. \code{the circular conditional error function ...}: the design has no
#' combination function, so no overall p-value of this kind exists (it has a conditional error function only). \code{second-stage data are ignored}: the first stage already
#' stopped the trial. \code{NA} in a bound: the family of designs has no member at that level (for example a very small confidence level with a binding futility rule).
#' @section Works with:
#' \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{cond_error}}, \code{\link{logrank_test}} (the stage-wise statistics), \code{\link{gs_monitor}} and \code{\link{gs_rci}} (the
#' counterparts for a planned group-sequential design), \code{\link{adaptive_plot}} (the p-value function with the exact bound and the median unbiased estimate;
#' needs the estimates, not the p-values, as input).
#' @section Validation:
#' The numerical examples of Wassmer and Brannath (2016, sec. 8.1.3 and 8.2.4) are reproduced (overall p-values 0.0271 and 0.0374, first-stage repeated p-value of Fisher's test 0.2288,
#' exact bound 0.0102 and 0.0738, repeated bound 0.0127 and 0.103); the inverse normal results agree with \pkg{rpact} (\code{getAnalysisResults}); coverage and the
#' size of the p-values are checked by simulation with an adaptive second stage.
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), ch. 8. \code{sx_references("adaptive_inference")}.
#'   \item Brannath, Posch and Bauer (2002). Recursive combination tests. Journal of the American Statistical Association 97:236-244.
#'   \item Lehmacher and Wassmer (1999). Adaptive sample size calculations in group sequential trials. Biometrics 55:1286-1290.
#' }
#' @seealso \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{gs_monitor}}, \code{\link{gs_rci}}
#' @examples
#' d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.00768)
#' # two stages of 20 observations each (se = 1 / sqrt(20)), no sample size change
#' adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(20))
#' # the second stage was enlarged to 60 observations after the interim analysis
#' adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(60))
#' # p-values only, Fisher's product test
#' adaptive_inference(adaptive_design("fisher", alpha = 0.025), p1 = 0.06, p2 = 0.1026)
#' @export
adaptive_inference <- function(design, p1 = NULL, p2 = NULL, est1 = NULL, se1 = NULL, est2 = NULL, se2 = NULL, level = NULL, w1 = NULL, rho = NULL, p = NULL) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXAdaptiveDesign)) stop("'design' must be a design from adaptive_design()", call. = FALSE)
  if (.ad_k(design) > 2L) {
    given <- c("p1", "p2", "est1", "se1", "est2", "se2", "w1", "rho")
    given <- given[!vapply(list(p1, p2, est1, se1, est2, se2, w1, rho), is.null, NA)]
    if (length(given)) stop(paste0("'", given, "'", collapse = ", "), if (length(given) > 1L) " belong" else " belongs", " to a design with two stages: this design has ", .ad_k(design),
                            " stages, give the stage-wise p-values in 'p'", call. = FALSE)
    return(.ad_inference_k(design, p, level))
  }
  if (!is.null(p)) stop("'p' belongs to a design with more than two stages: give 'p1' and 'p2'", call. = FALSE)
  s <- design@settings; r <- design@result
  if (s$test == "circular") stop("the circular conditional error function has no combination function, so no overall p-value of the stage-wise ordering, repeated p-value or confidence bound exists for it (W&B ch. 8 treats combination tests); use the inverse normal or Fisher's test in adaptive_design()", call. = FALSE)
  byp <- !is.null(p1) || !is.null(p2); byest <- !is.null(est1) || !is.null(se1) || !is.null(est2) || !is.null(se2)
  if (byp == byest) stop("give the p-values ('p1', 'p2') or the estimates ('est1', 'se1', 'est2', 'se2'), not both and not neither", call. = FALSE)
  num <- function(x, nm) if (!is.numeric(x) || !length(x) || any(is.nan(x)) || any(!is.na(x) & !is.finite(x))) stop("'", nm, "' must be numbers", call. = FALSE) else as.double(x)
  fill <- function(x, nm, n) {                                      # one value for all trials, or one for each
    x <- num(x, nm)
    if (!(length(x) %in% c(1L, n))) stop("'", nm, "' must have one value, or one for each of the ", n, " first-stage values", call. = FALSE)
    rep_len(x, n)
  }
  if (byp && (!is.null(w1) || !is.null(rho))) stop("'w1' and 'rho' belong to the point estimates: give 'est1', 'se1', 'est2' and 'se2'", call. = FALSE)
  if (byp) {
    if (is.null(p1)) stop("give 'p1' (the first-stage p-value)", call. = FALSE)
    p1 <- num(p1, "p1")
    if (anyNA(p1) || any(p1 <= 0 | p1 >= 1)) stop("'p1' must be numbers in (0, 1)", call. = FALSE)
    n <- length(p1)
    p2 <- if (is.null(p2)) rep(NA_real_, n) else fill(p2, "p2", n)
    if (any(!is.na(p2) & (p2 <= 0 | p2 >= 1))) stop("'p2' must be numbers in (0, 1) (NA while the second stage is missing)", call. = FALSE)
  } else {
    if (is.null(est1) || is.null(se1)) stop("give 'est1' and 'se1' (the first-stage estimate and standard error)", call. = FALSE)
    est1 <- num(est1, "est1"); n <- length(est1); se1 <- fill(se1, "se1", n)
    if (anyNA(est1) || anyNA(se1) || any(se1 <= 0)) stop("'est1' must be numbers and 'se1' positive numbers", call. = FALSE)
    if (is.null(est2) != is.null(se2)) stop("give both 'est2' and 'se2' or neither", call. = FALSE)
    est2 <- if (is.null(est2)) rep(NA_real_, n) else fill(est2, "est2", n)
    se2 <- if (is.null(se2)) rep(NA_real_, n) else fill(se2, "se2", n)
    if (any(is.na(est2) != is.na(se2)) || any(!is.na(se2) & se2 <= 0)) stop("'est2' and 'se2' must be given together, 'se2' positive", call. = FALSE)
    pz <- function(z) .gs_scales(rep(1, length(z)), z)$p      # one-sided p-value 1 - pnorm(z) by the core (information 1: only the p-value is used)
    p1 <- pz(.sx_ew("div", est1, se1))
    p2 <- ifelse(is.na(est2), NA_real_, pz(.sx_ew("div", ifelse(is.na(est2), 0, est2), ifelse(is.na(se2), 1, se2))))
    for (k in 1:2) if (any(list(p1, p2)[[k]] %in% c(0, 1)))
      stop("'est", k, "' is too large for 'se", k, "': the p-value of the stage is 0 or 1 in double precision", call. = FALSE)
  }
  if (is.null(level)) level <- .sx_ew("complement", s$alpha)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop("'level' must be one number in (0, 1)", call. = FALSE)
  test <- .ad_tests[[s$test]]
  a1 <- if (is.null(r$alpha1)) 0 else r$alpha1
  a0 <- s$futility; w <- s$weight
  stop1 <- .sx_cmp("le", p1, a1) | .sx_cmp("gt", p1, a0)
  if (any(stop1 & !is.na(p2))) warning("second-stage data are ignored for the trials that the first stage stops (p1 <= alpha1 or p1 > alpha0)", call. = FALSE)
  pv <- .ad_pvalue(test, s$alpha, a1, a0, w, s$grid, p1, p2)
  stage <- ifelse(stop1, 1L, ifelse(is.na(p2), NA_integer_, 2L))
  q <- ifelse(stop1, p1, pv$stage)
  q[is.nan(q)] <- NA_real_
  dec <- ifelse(is.na(q), "continue", ifelse(.sx_cmp("le", ifelse(is.na(q), 1, q), s$alpha), "reject", "retain"))
  out <- data.frame(stage = stage, decision = dec, p_value = q, p_repeated = ifelse(stop1 | is.na(p2), pv$rep1, pv$rep2))
  if (byest) {
    g <- .sx_ew("complement", level)
    b <- .ad_bound(test, s$alpha, a1, a0, w, s$grid, g, est1, se1, est2, se2)
    med <- .ad_bound(test, s$alpha, a1, a0, w, s$grid, 0.5, est1, se1, est2, se2)$exact
    ww <- if (is.null(w1)) { if (s$test == "inverse_normal") w else .sx_ew("sqrt", 0.5) } else w1
    if (!is.numeric(ww) || length(ww) != 1L || !is.finite(ww) || ww <= 0 || ww >= 1) stop("'w1' must be one number in (0, 1)", call. = FALSE)
    rr <- if (is.null(rho)) .sx_ew("mul", ww, ww) else rho
    if (!is.numeric(rr) || length(rr) != 1L || !is.finite(rr) || rr <= 0 || rr >= 1) stop("'rho' must be one number in (0, 1)", call. = FALSE)
    both <- !is.na(est2)
    es <- .ad_estimates(est1, se1, ifelse(both, est2, est1), ifelse(both, se2, se1), ww, rr)
    b$exact[is.nan(b$exact)] <- NA_real_; med[is.nan(med)] <- NA_real_
    out$lower_bound <- b$exact
    out$lower_bound_repeated <- ifelse(stop1 | is.na(est2), b$rep1, b$rep2)
    out$estimate_median_unbiased <- med
    out$estimate_adaptive <- ifelse(stop1, est1, ifelse(both, es$adaptive, NA_real_))
    out$estimate_fixed <- ifelse(stop1, est1, ifelse(both, es$fixed, NA_real_))
    out$estimate_ml <- ifelse(stop1, est1, ifelse(both, es$ml, NA_real_))
  }
  attr(out, "level") <- level
  if (byest) attr(out, "input") <- list(design = design, est1 = est1, se1 = se1, est2 = est2, se2 = se2)
  out
}

# ---- slice 5: survival layer (Wassmer and Brannath 2016, ch. 9; statistics-based layer, decision of 2026-12-06, no data-level truncation) ----
# Layout and argument checks only: the independent-increment statistics, the inverse normal statistic, the hazard ratio estimate and the repeated
# interval come from `sc_ad_surv` of the core; the weights and critical values of a design are read from the design.

#' Stage-wise statistics of an adaptive survival trial from cumulative log-rank statistics
#'
#' @description
#' Turns the cumulative one-sided log-rank statistics of a survival trial, observed at the end of each stage, into the independent stage-wise
#' statistics and p-values that the combination tests of \code{\link{adaptive_design}} need (the method of independent increments), with the
#' combined inverse normal statistic, the hazard ratio estimate, the repeated confidence interval of the hazard ratio and the stage-wise
#' estimate and standard error that \code{\link{adaptive_inference}} takes.
#'
#' \strong{Use it when} the endpoint is a survival time, the trial was planned with \code{\link{adaptive_design}} (or any combination test) and
#' the number of events of the later stages may be changed after an interim analysis: the log-rank statistic computed from all data to date is
#' not independent of the earlier one, so it cannot be a stage-wise statistic, and this function makes it so.
#'
#' \strong{Use something else when} the design is group-sequential and the number of events is as planned (\code{\link{gs_monitor}} takes the
#' cumulative statistics as they are), or when the endpoint is not a survival time (give the stage-wise p-values or estimates directly to
#' \code{\link{adaptive_analysis}} and \code{\link{adaptive_inference}}). The data-level approach by left truncation at the second stage
#' (Wassmer and Brannath 2016, sec. 9.1.2) is not built: the statistics of this function are the ones of sec. 9.1.1.
#'
#' @details At analysis \eqn{k = 1, \dots, K} let \eqn{LR_k}{LR_k} be the one-sided log-rank statistic of all subjects recruited so far, \eqn{d_k}{d_k} the
#' cumulative number of events and \eqn{r_k}{r_k} the allocation ratio. The statistic of stage \eqn{k} is
#' \eqn{Z_k = (\sqrt{d_k} LR_k - \sqrt{d_{k-1}} LR_{k-1}) / \sqrt{d_k - d_{k-1}}}{Z_k = (sqrt(d_k) LR_k - sqrt(d_(k-1)) LR_(k-1)) / sqrt(d_k - d_(k-1))}
#' (eq. 9.1; \eqn{LR_0 = d_0 = 0}{LR_0 = d_0 = 0}), approximately standard normal under the null hypothesis and independent of the earlier stages, with the stage-wise p-value
#' \eqn{p_k = 1 - \Phi(Z_k)}{p_k = 1 - pnorm(Z_k)}. The inverse normal statistic is
#' \eqn{(\sum_{j \le k} w_j^2)^{-1/2} \sum_{j \le k} w_j Z_j}{sum(w_j Z_j) / sqrt(sum(w_j^2))} (eq. 9.2), with the weights fixed before the trial,
#' \eqn{w_k = \sqrt{\tilde d_k - \tilde d_{k-1}}}{w_k = sqrt(dplan_k - dplan_(k-1))} for the planned cumulative events \eqn{\tilde d_k}{dplan_k}, \eqn{\tilde d_0 = 0}{dplan_0 = 0} (eq. 9.3); when
#' the observed events equal the planned ones the statistic is the usual log-rank statistic \eqn{LR_k}{LR_k}. The unadjusted hazard ratio estimate is
#' \eqn{\exp(-LR_k (1 + r_k)/\sqrt{d_k r_k})}{exp(-LR_k (1 + r_k) / sqrt(d_k r_k))} (eq. 9.5, from \eqn{E(LR_k) = \sqrt{d_k}\sqrt{r_k}/(1 + r_k) \log\omega}{E(LR_k) = sqrt(d_k) sqrt(r_k) / (1 + r_k) log(omega)}, eq. 9.6, with the
#' sign of this package: a hazard ratio below 1 favours the experimental arm and a positive statistic means benefit). The repeated confidence interval of the hazard ratio is
#' the set of values for which the inverse normal statistic, centred at its mean, stays inside \eqn{\pm u_k}{+-u_k} (eq. 9.7), with the critical value \eqn{u_k}{u_k} of the design at the stage;
#' it is valid at every analysis, whatever changed, and is derived for designs without a provision to stop in favour of the null hypothesis. The \code{est}
#' and \code{se} columns are the stage-wise estimate of \eqn{-\log} hazard ratio, \eqn{Z_k / g_k}{Z_k / g_k}, and its standard error \eqn{1/g_k}{1 / g_k}, where \eqn{g_k = (d_k c_k - d_{k-1} c_{k-1}) /
#' \sqrt{d_k - d_{k-1}}}{g_k = (d_k c_k - d_(k-1) c_(k-1)) / sqrt(d_k - d_(k-1))} is the mean of \eqn{Z_k}{Z_k} per unit of \eqn{-\log}{-log} hazard ratio (eq. 9.6 applied to the
#' increment, \eqn{c_k = \sqrt{r_k}/(1 + r_k)}{c_k = sqrt(r_k) / (1 + r_k)}); with equal allocation it is \eqn{2/\sqrt{d_k - d_{k-1}}}{2 / sqrt(d_k - d_(k-1))}. This is an extension of the book's
#' formulas to a single stage (project rule 10(c)), checked by simulation.
#'
#' @param lr the cumulative one-sided log-rank statistics \eqn{LR_1, \dots, LR_K}{LR_1, ..., LR_K}, positive when the experimental arm has fewer events than expected (benefit).
#'   One value per analysis made so far; the sign convention of \code{\link{gs_monitor}}. The signed square root of the chi-square statistic of \code{\link{logrank_test}} (for the sign see its \code{observed} and \code{expected}) is such a statistic.
#' @param events the cumulative numbers of events \eqn{d_1 < \dots < d_K}{d_1 < ... < d_K} at the same analyses (the events of all subjects, both arms).
#' @param ratio the allocation ratio (experimental to control), one number or one per analysis; default 1.
#' @param planned_events the planned cumulative numbers of events at the analyses (as many as the stages of the trial), from which the weights follow (eq. 9.3). Give this, or \code{weights}, or \code{design}.
#' @param weights the weights \eqn{w_1, \dots, w_K}{w_1, ..., w_K} of the inverse normal statistic (positive; only their ratios matter), as many as the analyses made.
#' @param design an inverse normal design from \code{\link{adaptive_design}}; its weights and its critical values (the first-stage level, the final critical value or the boundaries of a
#'   multi-stage design) are used.
#' @param crit the critical values \eqn{u_k}{u_k} (z scale, positive) of the stages, for the repeated confidence interval of the hazard ratio; \code{NA} for a stage without one. Default: from \code{design}, otherwise no interval.
#' @return A data frame with one row per analysis: \code{stage}, \code{events}, \code{lr}, \code{z} (eq. 9.1), \code{p}, \code{weight}, \code{z_combined} (eq. 9.2), \code{hr} (eq. 9.5), \code{hr_lower} and
#'   \code{hr_upper} (eq. 9.7; \code{NA} without critical values), \code{est} and \code{se} (stage-wise estimate of minus the log hazard ratio and standard error).
#' @section Interpreting the result:
#' The columns \code{p} (or \code{z}) are the stage-wise values to give to \code{\link{adaptive_analysis}} (\code{p1}, \code{z1}) and, with \code{est} and \code{se}, to
#' \code{\link{adaptive_inference}} (\code{est1}, \code{se1}, \code{est2}, \code{se2}); \code{z_combined} is the statistic to compare with the boundary of the inverse normal test. The hazard ratio and its
#' interval are on the usual scale (below 1: benefit). The interval is wider than the ordinary confidence interval of the Cox model because it is valid at every
#' analysis and after any change of the design.
#' @section Assumptions and how to check them:
#' The statistics are approximately independent only for a large number of events at every stage and constant allocation (eq. 9.1; with changing allocation the means
#' of the increments are those of eq. 9.6 and the approximation is weaker). The adaptation may use the survival data of the first stage, censored at the interim analysis, and
#' the interim log-rank statistic, but \emph{no other information on subjects who are still event free} (baseline covariates, surrogate or safety endpoints): such
#' information predicts the later events and can inflate the type I error rate, by up to a factor of two in extreme cases (Bauer and Posch 2004, in Wassmer and Brannath 2016, sec. 9.2). The proportional
#' hazards assumption is that of the log-rank test. The weights must be fixed before the first analysis; \code{planned_events} must be the plan, not the observed events.
#' @section Messages and common problems:
#' \code{events must increase}: each analysis needs more events than the one before. \code{give exactly one of}: the weights come from \code{planned_events}, \code{weights} or \code{design}. \code{the design has \dots stages}:
#' more analyses than stages. \code{built for the inverse normal test}: Fisher's test has no weights; use the \code{p} column with \code{\link{adaptive_inference}}.
#' @section Works with:
#' \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}} (events scale, \code{events1}, \code{events2}), \code{\link{adaptive_inference}}, \code{\link{logrank_test}}, \code{\link{gs_monitor}}, \code{\link{adaptive_plot}} (the hazard ratios with the repeated intervals).
#' @section Validation:
#' Equal planned and observed events give \eqn{Z_k}{Z_k} equal to the group-sequential increments and the combined statistic equal to \eqn{LR_k}{LR_k} (checked to 1e-12);
#' the independence, the standard normal distribution of \eqn{Z_k}{Z_k}, the coverage of the repeated interval and the type I error of the inverse normal test
#' with an event number changed after the interim analysis are checked by simulation of exponential survival trials with \code{\link{logrank_test}}. No other package offers this step.
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), ch. 9. \code{sx_references("adaptive_logrank")}.
#'   \item Wassmer (2006). Planning and analyzing adaptive group sequential survival trials. Biometrical Journal 48:714-729 (stated in Wassmer and Brannath 2016, sec. 9.1.1 and 9.4).
#' }
#' @seealso \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_inference}}, \code{\link{logrank_test}}
#' @examples
#' d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.0102)
#' # first stage: 60 events; the second stage was planned for 60 more and is enlarged to 100
#' adaptive_logrank(lr = c(1.1, 2.4), events = c(60, 160), design = d)
#' # planned events instead of a design
#' adaptive_logrank(lr = 1.1, events = 60, planned_events = c(60, 120))
#' @export
adaptive_logrank <- function(lr, events, ratio = 1, planned_events = NULL, weights = NULL, design = NULL, crit = NULL) {
  .sx_check_args()
  fin <- function(x, nm) if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x))) stop("'", nm, "' must be finite numbers", call. = FALSE) else as.double(x)
  lr <- fin(lr, "lr"); K <- length(lr)
  if (K > 64L) stop("at most 64 analyses", call. = FALSE)
  events <- fin(events, "events")
  if (length(events) != K) stop("'events' must have one value per analysis, like 'lr' (", K, ")", call. = FALSE)
  if (any(events <= 0) || (K > 1L && any(.sx_ew("sub", events[-1L], events[-K]) <= 0))) stop("the cumulative events must be positive and events must increase from one analysis to the next", call. = FALSE)
  ratio <- fin(ratio, "ratio")
  if (any(ratio <= 0) || !(length(ratio) %in% c(1L, K))) stop("'ratio' must be positive numbers, one or one per analysis", call. = FALSE)
  ratio <- rep_len(ratio, K)
  nsrc <- sum(!is.null(planned_events), !is.null(weights), !is.null(design))
  if (nsrc != 1L) stop("give exactly one of 'planned_events', 'weights' and 'design' (the weights of the inverse normal statistic are fixed before the trial)", call. = FALSE)
  w <- NULL; dplan <- NULL; u <- if (is.null(crit)) rep(NA_real_, K) else NULL
  if (!is.null(design)) {
    if (!S7::S7_inherits(design, SurvXAdaptiveDesign)) stop("'design' must be a design from adaptive_design()", call. = FALSE)
    s <- design@settings; r <- design@result
    if (s$test != "inverse_normal") stop("the weights of this function belong to the inverse normal test: this design is a ", .ad_label[[s$test]], " (built for the inverse normal test only); use the 'p' column with adaptive_inference() or adaptive_analysis()", call. = FALSE)
    kk <- .ad_k(design)
    if (K > kk) stop("the design has ", kk, " stages but ", K, " analyses were given", call. = FALSE)
    wd <- if (kk == 2L) c(s$weight, .sx_ew("sqrt", .sx_ew("sub", 1, .sx_ew("mul", s$weight, s$weight)))) else s$weights
    w <- wd[seq_len(K)]
    if (is.null(crit)) {
      cd <- if (kk == 2L) c(if (r$alpha1 > 0) .sx_ew("qnorm_comp", r$alpha1) else NA_real_, r$crit) else r$crit
      u <- cd[seq_len(K)]
    }
  } else if (!is.null(weights)) {
    w <- fin(weights, "weights")
    if (length(w) != K || any(w <= 0)) stop("'weights' must be ", K, " positive numbers (one per analysis)", call. = FALSE)
  } else {
    dplan <- fin(planned_events, "planned_events")
    if (length(dplan) < K) stop("'planned_events' must give the planned cumulative events of at least the ", K, " analyses made", call. = FALSE)
    dplan <- dplan[seq_len(K)]
    if (dplan[1L] <= 0 || (K > 1L && any(.sx_ew("sub", dplan[-1L], dplan[-K]) <= 0))) stop("'planned_events' must be positive and increasing", call. = FALSE)
  }
  if (!is.null(crit)) {
    if (!is.numeric(crit) || length(crit) != K || any(!is.na(crit) & (!is.finite(crit) | crit <= 0))) stop("'crit' must be ", K, " positive critical values (NA for a stage without one)", call. = FALSE)
    u <- as.double(crit)
  }
  o <- .ad_surv(lr, events, ratio, w, dplan, u)
  wk <- if (!is.null(w)) w else .sx_ew("sqrt", .sx_ew("sub", dplan, c(0, dplan[-K])))
  data.frame(stage = seq_len(K), events = events, lr = lr, z = o$z, p = o$p, weight = wk, z_combined = o$zin, hr = o$hr, hr_lower = o$lo, hr_upper = o$hi,
             est = o$est, se = o$se)
}
