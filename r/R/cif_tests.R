#' Pepe-Mori test and fixed-time test for cumulative incidence curves
#'
#' @description
#' Two further ways of comparing groups when there are competing risks, beside \code{\link{gray_test}} and
#' \code{\link{area_test}}:
#' \itemize{
#'   \item \code{pepe_mori_test()}: the test of Pepe and Mori (1993) for two groups, based on the weighted area between the
#'     two cumulative incidence curves of one cause (\code{type = "cif"}), or between the two conditional probability curves
#'     \eqn{CP(t) = P_R(t) / \{1 - P_D(t)\}}{CP(t) = P_R(t) / (1 - P_D(t))} (\code{type = "conditional"}): the probability of
#'     the event of interest by time \eqn{t} among subjects who have not had a competing event by then.
#'   \item \code{fixed_time_test()}: equality of the survival or cumulative incidence curves of \eqn{K \ge 2} groups at one
#'     time \code{t0} chosen before the data are examined (Klein and Moeschberger 2003, sec. 7.8).
#' }
#'
#' \strong{Use it when} the absolute risk of a cause is to be compared between groups with
#' competing risks: \code{pepe_mori_test()} over the whole follow-up (two groups, curves that do not
#' cross), \code{fixed_time_test()} at one clinically meaningful time fixed in advance (for example the
#' 5-year risk), also with delayed entry and for one event type.
#'
#' \strong{Use something else when} the curves may cross or there is delayed entry over the whole
#' follow-up (\code{\link{area_test}}); when the subdistribution hazards are to be compared, the most
#' common test in the literature (\code{\link{gray_test}}); when more than two groups are compared over
#' the whole follow-up (\code{\link{gray_test}}); or when covariates must be adjusted for
#' (\code{\link{fg}}, \code{\link{csc}}).
#'
#' @param time,status Observation time and status (0 = censored, 1, 2, ... = cause), as for \code{\link{gray_test}}.
#' @param group A variable defining the groups: exactly two groups for \code{pepe_mori_test()}, two or more for
#'   \code{fixed_time_test()}.
#' @param cause The cause whose curve is compared; the other causes are pooled as the competing event. For data with one
#'   event type (status 0/1), \code{fixed_time_test()} compares the survival curves.
#' @param tau The upper end of the integral. Default (\code{NULL}): the smaller of the two largest observation times, so that
#'   someone is under observation in both groups up to \code{tau}; a larger value is refused.
#' @param weight The weight function \eqn{W(t)}: \code{"censoring"} (default) is the weight of Pepe and Mori (1993, sec. 3),
#'   \eqn{W(t) = \hat C_1(t-) \hat C_2(t-) / \{(n_1/n) \hat C_1(t-) + (n_2/n) \hat C_2(t-)\}}{W(t) = C1(t-) C2(t-) / ((n1/n) C1(t-)
#'   + (n2/n) C2(t-))} with \eqn{\hat C_i}{Ci} the Kaplan-Meier estimate of the censoring time in group \eqn{i}; it gives less
#'   weight to late times, where few subjects remain under observation. \code{"censoring_competing"}: the same with
#'   \eqn{\hat C_i}{Ci} built from the censored observations and the competing events together, as in the program of
#'   Pintilie (2006, appendix B.3.2). \code{"one"}: \eqn{W(t) = 1}, the plain area between the curves (in the units of time).
#' @param type \code{"cif"} (default): cumulative incidence; \code{"conditional"}: conditional probability.
#' @param t0 The fixed time, a single number within the follow-up of every group.
#' @param entry Entry (left truncation) times or \code{NULL} (\code{fixed_time_test()} only).
#' @param variance The variance of the Aalen-Johansen estimate used by \code{fixed_time_test()}, as in \code{\link{aj}}:
#'   \code{"greenwood"} (default), \code{"aalen"} or \code{"ij"}.
#' @param timefix Merge times that differ only by rounding error (as \code{\link{Event}}).
#'
#' @details
#' \subsection{Pepe-Mori test}{
#' The statistic is \eqn{WP = \{n_1 n_2 / (n_1 + n_2)\}^{1/2} \int_0^\tau W(t) \{\hat P^1_R(t) - \hat P^2_R(t)\} dt}{WP = (n1 n2 /
#' (n1 + n2))^(1/2) integral_0^tau W(t) (P1(t) - P2(t)) dt} with the Aalen-Johansen estimates \eqn{\hat P^i_R}{Pi}; its variance
#' is the estimator of Theorem 1 of Pepe and Mori (1993), and \eqn{z = WP / \mathrm{se}}{z = WP / se} is compared with the
#' standard normal distribution (\code{statistic} is \eqn{z^2}{z^2}, chi-square with 1 df). A positive \eqn{z} means a higher
#' curve in the first group (the first level of \code{group}). The test is consistent against alternatives in which one curve
#' lies above the other; it can miss curves that cross, where the areas of opposite sign cancel (use \code{\link{area_test}},
#' which integrates the absolute difference). Unlike \code{\link{gray_test}}, which compares the subdistribution hazards, it
#' compares the curves themselves, so its result is read as a difference in absolute risk.
#'
#' The integral is computed exactly for the step functions: on each interval between consecutive observation times the
#' left-continuous \eqn{\hat C_i(t-)}{Ci(t-)} equals its value after the jump at the start of the interval. The program of
#' Pintilie (2006, appendix B.3.2) uses the value before that jump, so its results differ slightly from these with
#' \code{weight = "censoring_competing"}. Delayed entry and case weights are not covered by the
#' source and are not accepted.
#' }
#' \subsection{Fixed-time test}{
#' With \eqn{\hat\theta_k}{theta_k} the Aalen-Johansen estimate of the cumulative incidence of \code{cause} at \code{t0} in
#' group \eqn{k} (one minus the Kaplan-Meier estimate when there is one event type) and \eqn{V_k} its variance, the statistic
#' is the quadratic form (7.8.5) of Klein and Moeschberger (2003), chi-square with \eqn{K - 1} df under equality of the
#' \eqn{K} curves at \code{t0}; for two groups it is the square of
#' \eqn{(\hat\theta_1 - \hat\theta_2) / (V_1 + V_2)^{1/2}}{(theta1 - theta2) / sqrt(V1 + V2)}. The time must be fixed in
#' advance: choosing it after looking at the curves invalidates the p-value. The test with a transformation of the
#' estimates (log, complementary log-log, arcsine square root) of Klein et al. (2007) is not given.
#' }
#'
#' @section Interpreting the result:
#' \code{pepe_mori_test()}: \code{z} is positive when the curve of the first group (the first level of
#' \code{group}) is higher; \code{area} is the weighted area between the two curves in units of time
#' (with \code{weight = "one"}: the difference in restricted mean time lost to the cause up to
#' \code{tau}). A small \code{p.value} means that one curve lies above the other on average.
#' \code{fixed_time_test()}: \code{estimates} gives the risk (or survival) of each group at \code{t0}
#' with its standard error; a small \code{p.value} means that the curves differ at that time, and says
#' nothing about other times.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{(and independent entry for \code{fixed_time_test()}) within each
#'     group; not testable from the data.}
#'   \item{Curves that do not cross (Pepe-Mori)}{plot them (\code{plot(aj(...))}); if they cross, use
#'     \code{\link{area_test}}.}
#'   \item{\code{t0} and \code{tau} chosen in advance}{a time chosen after looking at the curves
#'     invalidates the p-value.}
#'   \item{Enough subjects at \code{t0}}{the number at risk is in \code{estimates}; with very few, the
#'     normal approximation of the fixed-time test is poor.}
#' }
#' @section Messages and common problems:
#' \itemize{
#'   \item "pepe_mori_test() compares exactly two groups (... given)"; "fixed_time_test() needs at
#'     least two groups".
#'   \item "no event of cause ..."; "status must be 0 (censored) or a cause 1, 2, ...".
#'   \item "tau is beyond the follow-up of one group" and "t0 = ... is beyond the follow-up of group ...":
#'     choose an earlier time.
#'   \item "the variance of Pepe and Mori (1993) cannot be computed: ..." and "the variance of the
#'     estimate at t0 is 0 in group(s) ...": the data at that time carry no information (no events or
#'     nobody at risk in a group).
#'   \item Delayed entry and case weights are not covered by the source of the Pepe-Mori test and are
#'     not accepted.
#' }
#' @section Works with:
#' \code{\link{aj}} (the curves; \code{aj(..., test = "pepe_mori")} prints this test with the
#' curves), \code{\link{gray_test}}, \code{\link{area_test}}, \code{\link{rmtl_test}}, and
#' \code{sx_references("pepe_mori_test")}. The results are lists with a common \code{print} method.
#' @section Validation:
#' \code{pepe_mori_test()} agrees with an independent implementation of the paper to
#' \eqn{1.6 \times 10^{-15}} (relative) on 20 data sets, and reproduces the program of Pintilie
#' (2006, appendix B.3.2) to \eqn{1.8 \times 10^{-15}} once that program's weight and discretisation
#' are used (\code{weight = "censoring_competing"}).
#' \code{fixed_time_test()} reproduces the worked example of Klein and
#' Moeschberger (2003, sec. 7.8) and agrees with \code{survival::survfit} and
#' \code{mstate::Cuminc} to \eqn{3 \times 10^{-14}}.
#'
#' @return A list. \code{pepe_mori_test()}: \code{method}, \code{cause}, \code{type}, \code{weight}, \code{statistic}
#'   (chi-square, 1 df), \code{df}, \code{p.value}, \code{z}, \code{estimate} (the scaled weighted integral \eqn{WP}),
#'   \code{se}, \code{area} (the unscaled integral) and \code{tau}. \code{fixed_time_test()}: \code{method}, \code{cause},
#'   \code{t0}, \code{statistic}, \code{df}, \code{p.value} and \code{estimates} (a data frame with the group, the estimate,
#'   its standard error and the number at risk at \code{t0}).
#'
#' @references
#' Pepe MS, Mori M (1993). Kaplan-Meier, marginal or conditional probability curves in summarizing competing risks failure
#' time data? Statistics in Medicine 12:737-751.
#'
#' Pintilie M (2006). Competing Risks: A Practical Perspective. Wiley, Chichester.
#'
#' Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer, New York.
#'
#' All references: \code{sx_references("pepe_mori_test")}, \code{sx_references("fixed_time_test")}.
#' @seealso \code{\link{gray_test}}, \code{\link{area_test}}, \code{\link{aj}} (\code{test = "pepe_mori"}),
#'   \code{\link{rmtl_test}}.
#' @examples
#' set.seed(5)
#' n <- 300
#' arm <- rbinom(n, 1, 0.5)
#' t1 <- rexp(n, ifelse(arm == 1, 0.15, 0.25)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8)
#' time <- pmin(t1, t2, cens)
#' cause <- ifelse(time == cens, 0, ifelse(time == t1, 1, 2))
#'
#' pepe_mori_test(time, cause, arm, cause = 1)
#' pepe_mori_test(time, cause, arm, cause = 1, type = "conditional")
#' fixed_time_test(time, cause, arm, t0 = 3, cause = 1)
#' @export
pepe_mori_test <- function(time, status, group, cause = 1L, tau = NULL, weight = c("censoring", "censoring_competing", "one"),
                           type = c("cif", "conditional"), timefix = TRUE) {
  .sx_check_args()
  weight <- match.arg(weight); type <- match.arg(type)
  n <- length(time)
  if (!is.numeric(time) || length(status) != n || length(group) != n) stop("time, status and group must have the same length", call. = FALSE)
  if (anyNA(time) || anyNA(status) || anyNA(group)) stop("missing values in time, status or group", call. = FALSE)
  if (length(cause) != 1L || !is.numeric(cause) || !is.finite(cause) || cause < 1 || cause != round(cause))
    stop("cause must be a single whole number >= 1", call. = FALSE)
  if (!is.null(tau) && (length(tau) != 1L || !is.numeric(tau) || !is.finite(tau)))
    stop("tau must be NULL or a single finite number", call. = FALSE)
  if (!is.numeric(status) || any(status < 0) || any(status != round(status)))
    stop("status must be 0 (censored) or a cause 1, 2, ...", call. = FALSE)
  if (isTRUE(timefix)) time <- .timefix_vec(time)
  g <- droplevels(as.factor(group))
  if (nlevels(g) != 2L) stop("pepe_mori_test() compares exactly two groups (", nlevels(g), " given)", call. = FALSE)
  if (!any(status == cause)) stop("no event of cause ", cause, call. = FALSE)
  r <- .C("SX_pepe_mori", as.integer(n), as.double(time), as.integer(status), as.integer(g) - 1L, as.integer(cause),
          if (is.null(tau)) NaN else as.double(tau), match(weight, c("censoring", "censoring_competing", "one")) - 1L,
          match(type, c("cif", "conditional")) - 1L, out = double(7), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L) stop("tau is beyond the follow-up of one group (the smaller of the two largest observation times)", call. = FALSE)
  if (r$rc == -5L) stop("the variance of Pepe and Mori (1993) cannot be computed: ",
                        if (type == "conditional") "the competing events reach a cumulative incidence of 1 before tau, or " else "",
                        "fewer than two subjects are at risk at an event time before tau; choose a smaller tau", call. = FALSE)
  .sx_rc(r$rc, "pepe_mori_test")
  o <- r$out
  .sx_test(list(method = paste0("Pepe and Mori test (", if (type == "cif") "cumulative incidence" else "conditional probability", ", weight ",
                       weight, ")"), cause = as.integer(cause), type = type, weight = weight, groups = levels(g),
       statistic = o[4L], df = 1L, p.value = o[5L], z = o[3L], estimate = o[1L], se = .sx_ew("sqrt", o[2L]), area = o[7L], tau = o[6L]))
}

#' @rdname pepe_mori_test
#' @export
fixed_time_test <- function(time, status, group, t0, cause = 1L, entry = NULL, variance = c("greenwood", "aalen", "ij"),
                            timefix = TRUE) {
  .sx_check_args()
  variance <- match.arg(variance)
  n <- length(time)
  if (!is.numeric(time) || length(status) != n || length(group) != n) stop("time, status and group must have the same length", call. = FALSE)
  if (!is.null(entry) && length(entry) != n) stop("entry must have the same length as time", call. = FALSE)
  if (anyNA(time) || anyNA(status) || anyNA(group) || (!is.null(entry) && anyNA(entry)))
    stop("missing values in time, status, group or entry", call. = FALSE)
  if (missing(t0) || length(t0) != 1L || !is.numeric(t0) || !is.finite(t0)) stop("t0 must be a single finite number", call. = FALSE)
  if (length(cause) != 1L || !is.numeric(cause) || !is.finite(cause) || cause < 1 || cause != round(cause))
    stop("cause must be a single whole number >= 1", call. = FALSE)
  if (!is.numeric(status) || any(status < 0) || any(status != round(status)))
    stop("status must be 0 (censored) or a cause 1, 2, ...", call. = FALSE)
  if (isTRUE(timefix)) time <- .timefix_vec(time)
  g <- droplevels(as.factor(group))
  G <- nlevels(g)
  if (G < 2L) stop("fixed_time_test() needs at least two groups", call. = FALSE)
  K <- max(status)
  if (cause > K) stop("no event of cause ", cause, call. = FALSE)
  one_type <- K == 1L
  est <- se <- atrisk <- numeric(G)
  for (j in seq_len(G)) {
    i <- g == levels(g)[j]
    tmax <- .sx_reduce("max", time[i])
    if (.sx_cmp("gt", t0, tmax)) stop("t0 = ", format(t0), " is beyond the follow-up of group ", levels(g)[j],
                                      " (largest observation time ", format(tmax), ")", call. = FALSE)
    ent <- if (is.null(entry)) NULL else as.double(entry[i])
    r <- .C("SX_aj", as.integer(sum(i)), as.integer(!is.null(ent)), if (is.null(ent)) double(1) else ent, as.double(time[i]),
            as.integer(status[i]), as.integer(K), match(variance, c("greenwood", "aalen", "ij")) - 1L, time = double(sum(i)),
            surv = double(sum(i)), cif = double(sum(i) * K), se = double(sum(i) * K), m = integer(1), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "fixed_time_test")
    m <- r$m; cif <- .matrix_rm(r$cif[seq_len(m * K)], m, K); sev <- .matrix_rm(r$se[seq_len(m * K)], m, K)
    est[j] <- .step_at(r$time[seq_len(m)], cif[, cause], t0, 0)
    se[j] <- .step_at(r$time[seq_len(m)], sev[, cause], t0, 0)
    atrisk[j] <- .sx_ew("sub", .sx_n_at_risk(time[i], t0), if (is.null(ent)) 0 else .sx_n_at_risk(ent, t0))
  }
  v <- .sx_ew("mul", se, se)
  r <- .C("SX_fixed_time_chisq", as.integer(G), as.double(est), as.double(v), out = double(3), rc = integer(1), NAOK = TRUE,
          PACKAGE = "SurvX")
  if (r$rc == -2L) {
    bad <- levels(g)[!.sx_cmp("gt", v, 0)]
    stop("the variance of the estimate at t0 is 0 in group(s) ", paste(bad, collapse = ", "),
         " (no event of cause ", cause, " before t0, or no subject left without it): the test is not defined at this t0", call. = FALSE)
  }
  .sx_rc(r$rc, "fixed_time_test")
  tab <- data.frame(group = levels(g), estimate = if (one_type) .sx_ew("complement", est) else est, se = se, at_risk = atrisk)
  names(tab)[2L] <- if (one_type) "survival" else paste0("cif.", cause)
  .sx_test(list(method = paste0("Test of equal ", if (one_type) "survival" else paste0("cumulative incidence of cause ", cause),
                       " at t0 = ", format(t0), " (Klein and Moeschberger 2003, eq. 7.8.5)"),
       cause = as.integer(cause), t0 = t0, statistic = r$out[1L], df = as.integer(r$out[2L]), p.value = r$out[3L], estimates = tab))
}
