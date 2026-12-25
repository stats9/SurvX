#' Restricted mean time lost to a cause (competing risks)
#'
#' @description
#' The restricted mean time lost (RMTL) to one cause up to a horizon \eqn{\tau}: the expected time, during the first
#' \eqn{\tau} units of follow-up, that a subject loses to that cause, estimated by the area under its Aalen-Johansen
#' cumulative incidence curve, with its standard error, for each group. With several groups the difference and the ratio
#' of each group with the first (reference) group are given, with confidence intervals and tests.
#'
#' \strong{Use it when} an effect measure in time units is wanted for a cause in the presence of competing events, without
#' proportional hazards ("over 5 years, the new treatment saved 0.3 years of life lost to cancer").
#'
#' \strong{Use something else when} covariates must be adjusted for (\code{\link{pseudo_glm}} with \code{type = "rmtl"}, or \code{\link{adjusted_risk}}),
#' when the question is the risk at one time point (\code{\link{aj}}), or when there is one event type and no delayed entry
#' (\code{\link{rmst}} gives the time lived instead of the time lost).
#' @param formula \code{Event(time, status) ~ group} (or \code{~ 1} for one group); \code{status} is 0 for censored and
#'   1, 2, ... for the cause. \code{Event(time, status, entry = e)} gives delayed entry (left truncation).
#' @param data a data frame.
#' @param tau one or several horizons (positive). Choose them before looking at the results and not beyond the follow-up of
#'   the data: after the last observed time the curve is extended with its last value.
#' @param cause the cause whose time lost is estimated; the other causes are competing events.
#' @param level confidence level.
#' @param variance \code{"greenwood"} (default), \code{"aalen"} or \code{"ij"}: the form of the variance of the hazard increments
#'   of the Aalen-Johansen estimator, as in \code{\link{aj}}. Without delayed entry \code{"ij"} equals \code{"greenwood"}.
#' @param band \code{"pointwise"} (default) or \code{"simultaneous"}: with several horizons the second gives, within each group, intervals
#'   \eqn{\hat\mu_j \pm c\, se_j} whose coverage holds jointly over all horizons (\eqn{c} the quantile of \eqn{\max_j |Z_j|} for a normal vector with the
#'   correlation of the estimates, simulated: Hothorn, Bretz and Westfall 2008).
#' @param scale \code{"identity"} (default): limits \eqn{\hat\mu \pm c\,se}; \code{"log"}: limits \eqn{\hat\mu \exp(\pm c\,se/\hat\mu)}, always positive,
#'   with better coverage in small and moderate samples (the area is bounded below by zero and skewed). Applies to the pointwise and the simultaneous intervals.
#' @param B number of simulated normal vectors for the simultaneous critical value (at least 100).
#' @param seed,rng as in \code{\link{area_test}}; used only for the simultaneous band and the max-|z| test.
#' @details
#' \deqn{\widehat{RMTL}_k(\tau) = \int_0^\tau \hat F_k(t)\,dt,}
#' the area under the cumulative incidence of cause \eqn{k} (Andersen 2013; Conner and Trinquart 2021). Its variance is the
#' delta method applied to the integral of \eqn{\hat F_k}: the derivative of \eqn{\hat F_k(t)} with respect to each increment of
#' the cause-specific cumulative hazards (Andersen et al. 1993, Section IV.4) is integrated over \eqn{[t_j, \tau]} and combined
#' with the covariance of the increments. The groups are independent, so the variance of a difference is the sum of the two
#' variances; the interval of the ratio is formed on the log scale (delta method). The sum of the restricted mean time lost to all
#' causes and the restricted mean survival time equals \eqn{\tau} (Andersen 2013).
#' @section Interpreting the result:
#' A value of 0.8 with \eqn{\tau} = 5 years means that, on average, a subject lost 0.8 of the first 5 years to the cause. The
#' difference between groups is in time units; a negative difference means less time lost in the group than in the reference.
#' Always state \eqn{\tau} and the cause together with the result.
#'
#' The ratio is the time lost in a group divided by that of the reference group (0.75: a quarter less time lost). With
#' \code{band = "simultaneous"} the intervals cover the values at all horizons together with probability \code{level}, so
#' they are wider than the pointwise ones; use them when several horizons are reported and read together.
#'
#' A sentence for a report: \emph{"Over 5 years, patients in arm B lost on average 0.62 years to relapse against 0.95 years
#' in arm A (difference -0.33 years, 95\% CI -0.58 to -0.08; restricted mean time lost, Aalen-Johansen estimator)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring (and entry)}{as for \code{\link{aj}}.}
#'   \item{Follow-up reaches \eqn{\tau}}{each group needs subjects at risk up to \eqn{\tau}; check the numbers at risk with
#'     \code{aj()}. After the last observed time the area is extended with the last value of the curve.}
#'   \item{\eqn{\tau} chosen in advance}{a horizon chosen after looking at the data invalidates the p-values.}
#'   \item{Normal approximation}{in small samples \code{scale = "log"} has better coverage (Monte Carlo of the package).}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{tau must be one or several positive finite numbers}}{give the horizons in the unit of \code{time}.}
#'   \item{\code{cause k: no events}}{the cause does not occur in the data (check the coding of \code{status}).}
#'   \item{\code{delayed entry: only n subject(s) at risk at the first event time}}{as in \code{\link{aj}}: the early part of
#'     the curve is unstable.}
#'   \item{\code{a standard error is zero or missing at some horizon}}{no event of the cause before a horizon; the
#'     simultaneous band needs positive standard errors: drop that horizon.}
#'   \item{\code{B must be a whole number >= 100}}{the simultaneous critical value is simulated.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame}, \code{plot} (\code{interval}, \code{legend}, \code{col}, \code{lty}, \code{lwd}; the five texts \code{title}, \code{subtitle},
#'     \code{xlab}, \code{ylab}, \code{caption} are the package text, a string or \code{NULL}), \code{vcov} (block-diagonal covariance of
#'     the estimates), \code{\link{sx_references}(fit)}.}
#'   \item{Tests}{\code{\link{rmtl_test}} (two groups, one or several horizons).}
#'   \item{Refused, with a message}{\code{coef}, \code{confint}, \code{logLik}, \code{predict}, \code{residuals} and the
#'     prediction measures: the result is a set of areas, not a model.}
#' }
#' @section Validation:
#' Area against \code{survival::survfit} (restricted mean in the state) to \eqn{3.1 \times 10^{-15}} and against
#' \code{mets::cif_yearslost} to \eqn{4.4 \times 10^{-15}}; standard error against \code{mets} to \eqn{1.6 \times 10^{-15}} and
#' against an independent numerical derivative to \eqn{5.6 \times 10^{-12}}. The standard error of \code{survfit} differs by up
#' to \eqn{1.8 \times 10^{-4}} because it applies the single-curve Kaplan-Meier formula to a state of a multi-state curve
#' (shown from its source). Monte Carlo with known truth (2000 replications): SE/SD 0.99 to 1.01 and coverage 0.944 to
#' 0.951 without entry.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{RMTLFit}. Slots: \code{estimates} (a data frame with \code{group}, \code{tau},
#'   \code{rmtl}, \code{se}, \code{lower}, \code{upper}), \code{contrasts} (for several groups: \code{group}, \code{reference},
#'   \code{tau}, difference and ratio with their standard errors, intervals and p-values; otherwise \code{NULL}), \code{tau},
#'   \code{cause}, \code{level}, \code{variance}, \code{counts} and \code{covariance} (one matrix per group: the covariance of the areas
#'   between the horizons; \code{vcov(fit)} gives the block-diagonal matrix of all estimates).
#' @references Andersen PK (2013). Decomposition of number of life years lost according to causes of death. Statistics in
#'   Medicine 32:5278-5285. Conner SC, Trinquart L (2021). Estimation and modeling of the restricted mean time lost in the
#'   presence of competing risks. Statistics in Medicine 40:2177-2196. All references: \code{sx_references("rmtl")}.
#' @seealso \code{\link{rmtl_test}}, \code{\link{rmst}}, \code{\link{aj}}, \code{\link{pseudo_glm}}
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
#' t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1)); t2 <- rexp(n, 0.04); cens <- runif(n, 2, 10)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' fit <- rmtl(Event(time, status) ~ arm, d, tau = c(3, 5), cause = 1)
#' fit
#' as.data.frame(fit)
#' @export
rmtl <- function(formula, data, tau, cause = 1L, level = 0.95, variance = c("greenwood", "aalen", "ij"),
                 band = c("pointwise", "simultaneous"), scale = c("identity", "log"), B = 10000L, seed = NULL,
                 rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  variance <- match.arg(variance)
  band <- match.arg(band)
  scale <- match.arg(scale)
  if (!is.numeric(tau) || !length(tau) || anyNA(tau) || any(!is.finite(tau)) || any(tau <= 0)) stop("tau must be one or several positive finite numbers", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("level must be a single number in (0, 1)", call. = FALSE)
  if (length(cause) != 1L || !is.numeric(cause) || is.na(cause) || cause < 1 || cause != round(cause)) stop("cause must be a single whole number >= 1", call. = FALSE)
  f <- .sx_groups(formula, data, what = "rmtl()", entry_ok = TRUE)
  K <- max(f$status)
  if (K < 1L) stop("no events", call. = FALSE)
  if (cause > K) stop("cause ", cause, " does not occur in the data (largest status: ", K, ")", call. = FALSE)
  tau <- sort(unique(as.double(tau)))
  levs <- levels(f$group); G <- length(levs); nt <- length(tau)
  mean <- se <- matrix(NA_real_, G, nt); covs <- list()
  cnt <- matrix(0L, G, K + 2L, dimnames = list(NULL, c("n", "censored", paste0("cause.", seq_len(K)))))
  for (gi in seq_len(G)) {
    i <- f$group == levs[gi]; n <- sum(i)
    ent <- if (is.null(f$entry)) NULL else f$entry[i]
    r <- .C("SX_rmtl", as.integer(n), as.integer(!is.null(ent)), if (is.null(ent)) double(1) else ent, f$time[i], f$status[i],
            as.integer(K), as.integer(cause), match(variance, c("greenwood", "aalen", "ij")) - 1L, as.integer(nt), tau,
            mean = double(nt), se = double(nt), cov = double(nt * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "rmtl")
    mean[gi, ] <- r$mean; se[gi, ] <- r$se
    covs[[levs[gi]]] <- matrix(r$cov, nt, nt, dimnames = list(format(tau, trim = TRUE), format(tau, trim = TRUE)))
    if (!is.null(ent) && any(f$status[i] > 0L)) {       # a tiny risk set at the first event time makes the area unstable
      tev <- f$time[i][f$status[i] > 0L]; t1 <- tev[.sx_which_min(tev)]
      y <- .sx_ew("sub", .sx_n_at_risk(f$time[i], t1), .sx_n_at_risk(ent, t1))
      if (.sx_cmp("lt", y, .aj_min_risk))
        warning("delayed entry: only ", format(y), " subject(s) at risk at the first event time", if (G > 1L) paste0(" in group ", levs[gi]),
                "; the area under the curve is unstable (consider a later start with a landmark)", call. = FALSE)
    }
    cnt[gi, ] <- c(n, tabulate(f$status[i] + 1L, K + 1L))
  }
  est <- data.frame(group = rep(levs, times = nt), tau = rep(tau, each = G), rmtl = as.vector(mean), se = as.vector(se),
                    stringsAsFactors = FALSE)
  w <- .sx_wald(est$rmtl, est$se, level, FALSE)
  est$lower <- w$lo; est$upper <- w$hi
  if (scale == "log") {                                  # exp(log(mu) -+ z se / mu): positive limits, better coverage in small samples
    wl <- .sx_wald(.sx_ew("log", est$rmtl), .sx_ew("div", est$se, est$rmtl), level, TRUE)
    est$lower <- wl$elo; est$upper <- wl$ehi
  }
  crit <- stats::setNames(rep(.zq(level), G), levs)
  if (band == "simultaneous" && nt > 1L) {
    seed <- .resolve_seed(seed, rng <- match.arg(rng), need = TRUE)
    for (gi in seq_len(G)) {
      cr <- .rmtl_maxabs(covs[[gi]], se[gi, ], B, .seed_plus(seed, gi - 1L), rng, level, NaN)
      crit[gi] <- cr$crit
      i <- est$group == levs[gi]
      if (scale == "log") {
        q <- .sx_ew("mul", .sx_ew("div", est$se[i], est$rmtl[i]), cr$crit)
        est$lower[i] <- .sx_ew("mul", est$rmtl[i], .sx_ew("exp", .sx_ew("neg", q)))
        est$upper[i] <- .sx_ew("mul", est$rmtl[i], .sx_ew("exp", q))
      } else {
        est$lower[i] <- .sx_ew("sub", est$rmtl[i], .sx_ew("mul", est$se[i], cr$crit))
        est$upper[i] <- .sx_ew("add", est$rmtl[i], .sx_ew("mul", est$se[i], cr$crit))
      }
    }
  }
  con <- NULL
  if (G > 1L) {
    rows <- list()
    for (ti in seq_len(nt)) for (gi in 2:G) {
      rows[[length(rows) + 1L]] <- c(gi, ti)
    }
    gi <- vapply(rows, `[`, 1L, FUN.VALUE = 1L); ti <- vapply(rows, `[`, 2L, FUN.VALUE = 1L)
    m1 <- mean[cbind(gi, ti)]; m0 <- mean[cbind(1L, ti)]; s1 <- se[cbind(gi, ti)]; s0 <- se[cbind(1L, ti)]
    dif <- .sx_ew("sub", m1, m0)
    dse <- .sx_ew("sqrt", .sx_ew("add", .sx_ew("mul", s1, s1), .sx_ew("mul", s0, s0)))
    wd <- .sx_wald(dif, dse, level, FALSE)
    lr <- .sx_ew("log", .sx_ew("div", m1, m0))
    q1 <- .sx_ew("div", s1, m1); q0 <- .sx_ew("div", s0, m0)
    lse <- .sx_ew("sqrt", .sx_ew("add", .sx_ew("mul", q1, q1), .sx_ew("mul", q0, q0)))
    wr <- .sx_wald(lr, lse, level, TRUE)
    con <- data.frame(group = levs[gi], reference = levs[1L], tau = tau[ti], difference = dif, se_difference = dse,
                      lower_difference = wd$lo, upper_difference = wd$hi, p_difference = wd$p,
                      ratio = wr$eest, lower_ratio = wr$elo, upper_ratio = wr$ehi, p_ratio = wr$p, stringsAsFactors = FALSE)
  }
  RMTLFit(model_call = cl, settings = .sx_settings(), estimates = est, contrasts = con, tau = tau, cause = as.integer(cause), K = as.integer(K),
          level = level, variance = variance, counts = .df(list(group = levs, counts = cnt)), covariance = covs,
          band = if (band == "simultaneous" && nt > 1L) "simultaneous" else "pointwise", critical = crit)
}

# max |Z| for Z ~ N(0, correlation of cv): critical value of the level and the simulated p-value of `observed` (core, ADR-008 seeds)
.rmtl_maxabs <- function(cv, se, B, seed, rng, level, observed) {
  p <- length(se)
  if (anyNA(se) || any(!(se > 0))) stop("a standard error is zero or missing at some horizon (no event of the cause up to it?): simultaneous inference needs positive standard errors", call. = FALSE)
  corr <- .sx_ew("div", cv, .sx_ew("mul", rep(se, times = p), rep(se, each = p)))
  if (length(B) != 1L || !is.numeric(B) || !is.finite(B) || B < 100 || B != round(B)) stop("B must be a whole number >= 100", call. = FALSE)
  r <- .with_seed(seed, .C("SX_mvn_maxabs", as.integer(p), as.double(t(corr)), as.integer(B), as.double(seed), as.double(level), as.double(observed),
                           crit = double(1), p = double(1), rc = integer(1), use_r = as.integer(!.seed_core(seed)), NAOK = TRUE, PACKAGE = "SurvX"))
  if (r$rc == -4L) stop("the estimated covariance of the areas at the horizons is not a valid covariance matrix (not positive semi-definite)", call. = FALSE)
  .sx_rc(r$rc, "rmtl")
  list(crit = r$crit, p = r$p)
}

# the covariance matrix of the areas: one block per group over its horizons (groups are independent); rows named "group, tau"
S7::method(vcov, RMTLFit) <- function(object, ...) {
  e <- object@estimates; nm <- paste0(e$group, ", tau = ", format(e$tau, trim = TRUE))
  V <- matrix(0, nrow(e), nrow(e), dimnames = list(nm, nm))
  for (g in names(object@covariance)) { i <- which(e$group == g); V[i, i] <- object@covariance[[g]][match(e$tau[i], object@tau), match(e$tau[i], object@tau)] }
  V
}

.rmtl_label <- function(x) paste0("Restricted mean time lost to cause ", x@cause, " (area under the Aalen-Johansen cumulative incidence), ",
                                  .pct(x@level), " confidence intervals")

.rmtl_lines <- function(x) {
  e <- x@estimates
  tab <- data.frame(group = e$group, tau = format(e$tau, trim = TRUE), RMTL = .num(e$rmtl), se = .num(e$se),
                    CI = .ci_text(e$lower, e$upper, 3L), stringsAsFactors = FALSE)
  if (nlevels(factor(e$group)) == 1L) tab <- tab[-1L]
  out <- c(.rmtl_label(x), if (x@band == "simultaneous") "Simultaneous (max-|z|) bands over the horizons within each group", "", .table_lines(tab))
  if (!is.null(x@contrasts)) {
    k <- x@contrasts
    ct <- data.frame(group = paste0(k$group, " vs ", k$reference), tau = format(k$tau, trim = TRUE),
                     difference = .num(k$difference), CI = .ci_text(k$lower_difference, k$upper_difference, 3L),
                     p = .pval(k$p_difference), ratio = .num(k$ratio), ratio_CI = .ci_text(k$lower_ratio, k$upper_ratio, 3L),
                     stringsAsFactors = FALSE)
    out <- c(out, "", "Contrasts with the first group (difference of the areas, ratio of the areas):", .table_lines(ct))
  }
  out
}

S7::method(print, RMTLFit) <- function(x, ...) {
  cat(c(.rmtl_lines(x), "", .method_lines(.method_keys(x))), sep = "\n")
  invisible(x)
}

S7::method(summary, RMTLFit) <- function(object, ...) {
  tabs <- list(estimates = object@estimates)
  if (!is.null(object@contrasts)) tabs$contrasts <- object@contrasts
  FitSummary(model_call = object@model_call, coefficients = NULL, tables = tabs, text = .rmtl_lines(object))
}

S7::method(as.data.frame, RMTLFit) <- function(x, ...) x@estimates

S7::method(plot, RMTLFit) <- function(x, col = NULL, lty = NULL, lwd = 1.5, interval = TRUE, legend = TRUE,
                                      title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  e <- x@estimates; g <- unique(e$group); tt <- x@tau
  cols <- if (is.null(col)) .okabe_ito[(seq_along(g) - 1L) %% length(.okabe_ito) + 1L] else rep_len(col, length(g))
  lty <- .sx_lty(length(g), lty); pch <- rep_len(c(19, 17, 15, 18, 1, 2, 0, 5), length(g))
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Restricted mean time lost to cause ", x@cause, " by horizon", if (interval) paste0(", with ", x@band, " intervals") else ""),
                          xlab = "tau", ylab = paste0("Restricted mean time lost to cause ", x@cause)), title, subtitle, xlab, ylab, caption)
  leg <- if (length(g) > 1L && isTRUE(legend)) as.character(g) else NULL
  op <- .sx_base_margins(lb, leg); on.exit(graphics::par(op))
  .sx_canvas(list(...), range(tt), range(c(0, if (interval) c(e$lower, e$upper) else e$rmtl), na.rm = TRUE), type = "n",
                 xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab)
  for (j in seq_along(g)) {
    r <- e[e$group == g[j], ]
    if (length(tt) <= 12L) {
      if (interval) graphics::segments(r$tau, r$lower, r$tau, r$upper, col = cols[j], lwd = lwd)
      graphics::points(r$tau, r$rmtl, col = cols[j], pch = pch[j], type = "b", lty = lty[j], lwd = lwd)
    } else {                                      # a fine grid of horizons: the curve and its band
      if (interval) .band(r$tau, r$lower, r$upper, cols[j])
      graphics::lines(r$tau, r$rmtl, col = cols[j], lwd = lwd, lty = lty[j])
    }
  }
  if (!is.null(leg)) .sx_legend_below(leg, col = cols, lty = lty, lwd = lwd, pch = if (length(tt) <= 12L) pch else NA)
  .sx_decorate(lb, leg)
  invisible(x)
}

#' Test of equal restricted mean time lost in two groups
#'
#' @description
#' Wald test that the restricted mean time lost to a cause up to \eqn{\tau} (the area under the Aalen-Johansen cumulative
#' incidence, see \code{\link{rmtl}}) is the same in two independent groups: \eqn{z = (\hat\mu_1 - \hat\mu_0) / \sqrt{se_1^2 + se_0^2}}.
#' Delayed entry is allowed (\code{Event(time, status, entry = e)}).
#'
#' \strong{Use it when} two groups (for example two arms of a trial) are to be compared by the time lost to a cause over a
#' fixed horizon, an effect measure that needs no proportional hazards and is reported in time units.
#'
#' \strong{Use something else when} the cumulative incidence curves as a whole are to be compared (\code{\link{gray_test}},
#' \code{\link{area_test}}, \code{\link{pepe_mori_test}}), the risk at one time (\code{\link{fixed_time_test}}), more than two
#' groups (\code{\link{rmtl}} gives every group against the reference), or covariates must be adjusted for
#' (\code{\link{pseudo_glm}} with \code{type = "rmtl"}).
#' @inheritParams rmtl
#' @param formula \code{Event(time, status) ~ group} with exactly two groups; \code{status} is 0 for censored and 1, 2, ...
#'   for the causes. \code{Event(time, status, entry = e)} gives delayed entry (left truncation).
#' @param cause the cause whose time lost is compared; the other causes are competing events.
#' @param level confidence level of the interval of the difference.
#' @param B,seed,rng the number of simulated vectors, the seed and the generator of the max-|z| test (as in \code{\link{rmtl}}).
#' @param tau one or several horizons. With several, the joint test (chi-square with one degree of freedom per horizon) of a zero
#'   difference at every horizon is given, from the covariance of the areas between the horizons.
#' @return A list with \code{method}, \code{cause}, \code{tau}, \code{estimate} (the RMTLs), \code{difference},
#'   \code{se}, \code{statistic} (z for one horizon, the chi-square for several), \code{p.value}, \code{conf.int} and \code{level};
#'   for several horizons also \code{df}, \code{by_tau} (the difference, standard error, z, p-value and interval at each horizon) and \code{max_z}
#'   (the max-|z| test: \code{statistic}, simulated \code{p.value}, the simultaneous \code{critical} value and the simultaneous \code{lower} and \code{upper} limits of the differences).
#' @details
#' The two groups are independent, so the variance of the difference is the sum of the two variances of \code{\link{rmtl}}
#' (delta method on the hazard increments, or the infinitesimal jackknife with delayed entry). With several horizons the
#' joint Wald statistic \eqn{d^\top V^{-1} d} uses the covariance \eqn{V} of the differences between the horizons and has a
#' chi-square distribution with one degree of freedom per horizon; the max-|z| test takes the largest standardised difference
#' and its p-value from the simulated distribution of \eqn{\max_j |Z_j|} under the same correlation (Hothorn, Bretz and
#' Westfall 2008).
#' @section Interpreting the result:
#' \code{difference} is the time lost in the second group minus that in the first (reference) group, in the time unit of the
#' data; a negative value means less time lost in the second group. A small p-value means that the times lost differ at
#' \eqn{\tau}; with several horizons the chi-square tests whether they differ at any of them, and \code{max_z} says at which
#' horizons (its limits are simultaneous). In the Monte Carlo of the package the max-|z| test kept its size (0.044) and had
#' more power than the chi-square test (0.655 against 0.57).
#' @section Assumptions and how to check them:
#' As for \code{\link{rmtl}}: independent censoring and entry, follow-up up to \eqn{\tau} in both groups, \eqn{\tau} fixed in
#' advance. The two groups must be independent (different subjects).
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{rmtl_test() needs exactly two groups}}{use \code{\link{rmtl}} for more groups.}
#'   \item{\code{the covariance matrix of the differences at the horizons is singular}}{horizons too close or without events
#'     between them; use fewer horizons.}
#'   \item{Messages of \code{\link{rmtl}}}{the estimates are computed by \code{rmtl()}, whose checks apply.}
#' }
#' @section Works with:
#' The result is a list (see Value) with its own \code{print} method; it is not a model and is not accepted by \code{predict} or the prediction measures.
#' The estimates behind it are those of \code{\link{rmtl}} with the same arguments.
#' @section Validation:
#' The difference and its standard error are those of \code{\link{rmtl}} (validated there); the covariance between horizons
#' agrees with a bootstrap (standard errors within 1.6\%, correlations within 0.007) and with a Monte Carlo with known truth
#' (variance ratio 0.996 to 1.028); the simultaneous critical value agrees with \code{mvtnorm::qmvnorm} to 0.0038.
#' @references
#' Conner SC, Trinquart L (2021). Estimation and modeling of the restricted mean time lost in the presence of competing risks.
#'   Statistics in Medicine 40:2177-2196.
#'
#' Hothorn T, Bretz F, Westfall P (2008). Simultaneous inference in general parametric models. Biometrical Journal
#'   50:346-363.
#'
#' All references: \code{sx_references("rmtl_test")}.
#' @seealso \code{\link{rmtl}}, \code{\link{gray_test}}, \code{\link{area_test}}
#' @examples
#' set.seed(2)
#' n <- 200
#' d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
#' t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1)); t2 <- rexp(n, 0.04); cens <- runif(n, 2, 10)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' rmtl_test(Event(time, status) ~ arm, d, tau = 5)
#' @export
rmtl_test <- function(formula, data, tau, cause = 1L, level = 0.95, variance = c("greenwood", "aalen", "ij"), B = 10000L, seed = NULL,
                      rng = c("R", "core")) {
  .sx_check_args()
  given <- !is.null(seed)
  if (!missing(data)) data <- .sx_data(data)
  if (length(tau) > 1L && B < 100) stop("B must be a whole number >= 100: with several values of tau the p-value of the largest difference is simulated", call. = FALSE)
  fit <- rmtl(formula, data, tau = tau, cause = cause, level = level, variance = variance)
  k <- fit@contrasts
  if (is.null(k) || nlevels(factor(k$group)) != 1L) stop("rmtl_test() needs exactly two groups", call. = FALSE)
  e <- fit@estimates; nt <- length(fit@tau)
  by_tau <- data.frame(tau = k$tau, difference = k$difference, se = k$se_difference, z = .sx_ew("div", k$difference, k$se_difference),
                       p.value = k$p_difference, lower = k$lower_difference, upper = k$upper_difference)
  out <- list(method = "Wald test of the difference of restricted mean times lost", cause = fit@cause, tau = fit@tau,
              estimate = stats::setNames(e$rmtl, paste0(e$group, ", tau = ", format(e$tau, trim = TRUE))), difference = k$difference,
              se = k$se_difference, statistic = by_tau$z, p.value = k$p_difference,
              conf.int = if (nt == 1L) c(k$lower_difference, k$upper_difference) else rbind(by_tau$lower, by_tau$upper), level = level)
  if (nt > 1L) {
    # joint test that the difference is zero at every horizon: the groups are independent, so the covariance of the vector of
    # differences is the sum of the two covariance matrices of the areas
    cv <- .sx_ew("add", fit@covariance[[k$group[1L]]], fit@covariance[[k$reference[1L]]])
    r <- .C("SX_wald_quad", as.integer(nt), as.double(k$difference), as.double(t(cv)), stat = double(1), p = double(1), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    if (r$rc == -4L) stop("the covariance matrix of the differences at the horizons is singular (horizons too close, or no events between them): use fewer horizons", call. = FALSE)
    .sx_rc(r$rc, "rmtl_test")
    out$by_tau <- by_tau
    out$statistic <- r$stat; out$df <- nt; out$p.value <- r$p
    out$method <- "Joint Wald test (chi-square) of equal restricted mean times lost at several horizons"
    # max-|z| test over the horizons: the null distribution of max_j |z_j| is that of the maximum of a normal vector with the
    # correlation of the differences; the p-value is simulated, and `simultaneous` gives the matching bands of the differences
    sed <- k$se_difference
    seed <- .resolve_seed(seed, rng <- match.arg(rng), need = TRUE)
    zmax <- max(abs(by_tau$z))
    mz <- .rmtl_maxabs(cv, sed, B, seed, rng, level, zmax)
    out$max_z <- list(statistic = zmax, p.value = mz$p, critical = mz$crit, B = as.integer(B),
                      lower = .sx_ew("sub", k$difference, .sx_ew("mul", sed, mz$crit)), upper = .sx_ew("add", k$difference, .sx_ew("mul", sed, mz$crit)))
  }
  if (is.null(out$max_z)) seed <- NULL else attr(out, "seed") <- as.integer(seed)
  .sx_test(.sx_record(out, "rmtl_test", environment(), c("formula", "data"), given))
}
