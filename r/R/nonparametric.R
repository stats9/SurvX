#' Comparing groups: log-rank test and Gray's test
#'
#' @description
#' Tests whether two or more groups differ, without any model for the covariates.
#' \itemize{
#'   \item \code{logrank_test()}: equality of the \emph{survival curves} (one event type), the
#'     log-rank test (Mantel 1966; Peto and Peto 1972) and the \eqn{G^\rho} family of Harrington and
#'     Fleming (1982), optionally stratified.
#'   \item \code{gray_test()}: equality of the \emph{cumulative incidence} of one cause when there are
#'     competing events (Gray 1988).
#' }
#' \code{\link{km}} and \code{\link{aj}} run these tests automatically when the formula has groups;
#' call these functions directly for the \eqn{G^\rho} weights, for a stratified test, or when the
#' data are in vectors.
#'
#' \strong{Use it when} the question is "do these groups (arms, stages, centres) have the same
#' survival, or the same cumulative incidence of a cause?", with right-censored data and no
#' covariate adjustment, as the primary test of a randomised trial or as a first comparison.
#'
#' \strong{Use something else when} the effect has to be adjusted for other covariates
#' (\code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}), or when you need an effect size
#' (a hazard ratio from \code{cox}, or a difference in restricted mean survival time from
#' \code{\link{rmst}}).
#' @param time follow-up time (numeric vector).
#' @param status \code{logrank_test}: 0 = censored, any positive value = event.
#'   \code{gray_test}: 0 = censored, 1, 2, ... = cause.
#' @param group the groups to compare (any vector; it is converted to a factor). At least two
#'   groups.
#' @param strata optional stratification variable: the comparison is made within each stratum and
#'   the results are combined, so that a difference between strata (centres, for example) is not
#'   mistaken for a difference between groups.
#' @param rho \code{logrank_test}: the \eqn{G^\rho} weight \eqn{\hat S(t-)^\rho}. \code{0} (default)
#'   is the log-rank test, which has the most power when the hazards are proportional; \code{1} is
#'   the Peto-Peto version of the Wilcoxon test, which gives more weight to early differences.
#'   \code{gray_test}: the exponent of Gray's weight function (0 by default, as in
#'   \code{cmprsk::cuminc}).
#' @param cause \code{gray_test}: the cause whose cumulative incidence is compared.
#' @param timefix treat times that differ only by rounding as tied (see \code{\link{Event}}).
#' @details
#' \subsection{Log-rank and \eqn{G^\rho} tests}{
#' At every event time \eqn{t}, the observed number of events in each group is compared with the
#' number expected if all groups had the same hazard, given the numbers at risk. With weights
#' \eqn{w(t) = \hat S(t-)^\rho} (\eqn{\hat S} the pooled Kaplan-Meier estimate), the statistic is
#' \eqn{U^\top V^{-} U}, where \eqn{U} sums \eqn{w(t)(O - E)} over the event times and \eqn{V} is
#' its hypergeometric variance; under the null hypothesis it has a chi-square distribution with
#' (number of groups - 1) degrees of freedom. Stratified: \eqn{U} and \eqn{V} are summed over strata.
#' A group that is never at risk together with another group at an event time carries no information (its variance is 0):
#' it is left out of the statistic and of the degrees of freedom, as in \code{survival::survdiff}. The same rule is used in
#' \code{gray_test()}.
#' }
#' \subsection{Gray's test}{
#' Compares weighted averages of the subdistribution hazards of the cause across groups (Gray 1988,
#' with the variance of that paper), as in \code{cmprsk::cuminc}. It tests the cumulative
#' incidence, not the cause-specific hazard: a treatment that reduces only competing deaths can
#' increase the cumulative incidence of the cause, and Gray's test then detects that increase.
#' }
#' @section Interpreting the result:
#' A small p-value means that the curves (survival, or cumulative incidence of the cause) are not
#' all equal. The test says nothing about the size of the difference: report the curves
#' (\code{plot(km(...))}, \code{plot(aj(...))}), the median survival per group, or an effect
#' estimate. \code{observed} and \code{expected} of the log-rank test show which group has more
#' events than expected. The log-rank test can miss curves that cross (the early and late
#' differences cancel); then look at the curves and consider \code{rho = 1} or \code{\link{rmst}}.
#'
#' A sentence for a report: \emph{"Overall survival differed between the arms (log-rank test,
#' chi-square 7.9 on 1 df, p = 0.005)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{in every group censoring is unrelated to the risk of the event; it
#'     cannot be tested. Very different follow-up between groups deserves a look (reverse Kaplan-Meier).}
#'   \item{Power depends on the shape of the difference}{the log-rank test is most powerful when the
#'     hazards are proportional (check with \code{\link{ph_test}} on \code{cox(Event(time, status) ~ group)});
#'     with crossing curves its power is low and \code{rho = 1}, \code{\link{rmst}} or a test of the curves at a
#'     fixed time (\code{\link{fixed_time_test}}) are more informative.}
#'   \item{Gray's test}{compares subdistribution hazards; under crossing cumulative incidences
#'     \code{\link{area_test}} or \code{\link{pepe_mori_test}} are more appropriate.}
#'   \item{No delayed entry}{both tests use risk sets from time 0.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{group: at least two groups are needed}}{\code{group} has one level after removing unused levels.}
#'   \item{\code{takes vectors, ...; for a formula use ...}}{a formula was given as \code{time}; give the three vectors, or
#'     let \code{\link{km}} or \code{\link{aj}} compute the test from a formula.}
#'   \item{\code{times must be finite and non-negative}}{a time is negative, missing or infinite; times are counted from the
#'     origin of the follow-up.}
#'   \item{A p-value of exactly 1 or \code{NaN}}{no event in the data, or no event of the cause.}
#'   \item{\code{status} with several causes in \code{logrank_test()}}{every positive value counts as an
#'     event, so all causes are pooled; use \code{gray_test()} for one cause.}
#' }
#' @section Works with:
#' The result is a list (\code{statistic}, \code{df}, \code{p.value}, ...) with its own \code{print} method; it is used by
#' \code{\link{km}} and \code{\link{aj}} and can be put in a table with \code{unlist()}. It is not a model
#' and is not accepted by the model functions (\code{predict}, \code{\link{assess}}).
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}): the log-rank, Peto-Peto and stratified statistics agree with
#' \code{survival::survdiff} to a relative \eqn{3 \times 10^{-6}}, and Gray's statistics with
#' \code{cmprsk::cuminc} to \eqn{10^{-11}}, on 81 data sets. In a Monte Carlo study (1000
#' replications) the size of the log-rank test was 4.1 to 5.7\% and that of Gray's test 3.6 to 4.9\%
#' at the 5\% level.
#' @return
#' A list with \code{method}, \code{statistic} (chi-square), \code{df}, \code{p.value}; for
#' \code{logrank_test} also \code{observed} and \code{expected} (number of events per group), for
#' \code{gray_test} also \code{cause}.
#' @references
#' \emph{Log-rank test:}
#' Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its
#'   consideration. Cancer Chemotherapy Reports 50:163-170.
#' Peto R, Peto J (1972). Asymptotically efficient rank invariant test procedures. Journal of the
#'   Royal Statistical Society, Series A 135:185-207.
#'
#' \emph{\eqn{G^\rho} family:}
#' Harrington DP, Fleming TR (1982). A class of rank test procedures for censored survival data.
#'   Biometrika 69:553-566.
#'
#' \emph{Gray's test:}
#' Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing
#'   risk. Annals of Statistics 16:1141-1154.
#'
#' All references: \code{sx_references("logrank_test")}, \code{sx_references("gray_test")}.
#' @seealso
#' \code{\link{km}} and \code{\link{aj}} (curves with the tests), \code{\link{rmst}},
#' \code{\link{cox}}, \code{\link{fg}}.
#' @examples
#' set.seed(1)
#' n <- 200
#' arm <- rep(c("A", "B"), each = n / 2)
#' centre <- sample(c("c1", "c2"), n, TRUE)
#' t <- rexp(n, ifelse(arm == "B", 0.7, 1)); cens <- runif(n, 0, 3)
#' time <- pmin(t, cens); status <- as.integer(t <= cens)
#'
#' logrank_test(time, status, arm)                    # log-rank
#' logrank_test(time, status, arm, rho = 1)           # Peto-Peto (early differences)
#' logrank_test(time, status, arm, strata = centre)   # stratified by centre
#'
#' ## competing risks: does the cumulative incidence of cause 1 differ?
#' cause <- ifelse(status == 1, sample(1:2, n, TRUE, prob = c(0.6, 0.4)), 0)
#' gray_test(time, cause, arm, cause = 1)
#' @export
logrank_test <- function(time, status, group, strata = NULL, rho = 0, timefix = TRUE) {
  .sx_check_args()
  if (inherits(time, "formula"))
    stop("logrank_test() takes vectors, logrank_test(time, status, group); for a formula use km(Event(time, status) ~ group, data), which reports the test", call. = FALSE)
  .sx_check_vectors(time = time, status = status, group = group, strata = strata)
  if (!is.numeric(time)) stop("time must be numbers, one per subject", call. = FALSE)
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho)) stop("rho must be one finite number", call. = FALSE)
  if (isTRUE(timefix)) time <- .timefix_vec(time)
  # a factor without unused levels (as km() and aj() pass it) is used as it is: droplevels() costs
  # more than the test itself on small data
  g <- if (is.factor(group) && all(tabulate(as.integer(group), nlevels(group)) > 0L)) group else droplevels(as.factor(group))
  K <- nlevels(g); n <- length(time)
  # the core reads n values of every vector: a shorter one would be read beyond its end
  if (length(status) != n || length(group) != n) stop("time, status and group must have the same length", call. = FALSE)
  if (!is.null(strata) && length(strata) != n) stop("strata must have the same length as time", call. = FALSE)
  if (!is.numeric(status) && !is.logical(status)) stop("status must be numeric or logical, 0 for censored", call. = FALSE)
  if (K < 2L) stop("group: at least two groups are needed", call. = FALSE)
  st <- if (is.null(strata)) integer(n) else as.integer(as.factor(strata)) - 1L
  r <- .C("SX_logrank", as.integer(n), as.double(time), as.integer(status > 0), as.integer(g) - 1L, as.integer(K),
          as.integer(!is.null(strata)), as.integer(st), as.double(rho),
          stat = double(1), df = integer(1), p = double(1), obs = double(K), exp = double(K), var = double(K * K),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "logrank_test")
  .sx_test(list(method = if (rho == 0) "log-rank test" else paste0("G-rho test, rho = ", rho),
                statistic = r$stat, df = r$df, p.value = r$p,
                observed = stats::setNames(r$obs, levels(g)), expected = stats::setNames(r$exp, levels(g))))
}

#' @rdname logrank_test
#' @export
gray_test <- function(time, status, group, cause = 1L, strata = NULL, rho = 0, timefix = TRUE) {
  .sx_check_args()
  if (inherits(time, "formula"))
    stop("gray_test() takes vectors, gray_test(time, status, group); for a formula use aj(Event(time, status) ~ group, data), which reports the test", call. = FALSE)
  .sx_check_vectors(time = time, status = status, group = group, strata = strata)
  if (!is.numeric(time)) stop("time must be numbers, one per subject", call. = FALSE)
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho)) stop("rho must be one finite number", call. = FALSE)
  if (isTRUE(timefix)) time <- .timefix_vec(time)
  # a factor without unused levels (as km() and aj() pass it) is used as it is: droplevels() costs
  # more than the test itself on small data
  g <- if (is.factor(group) && all(tabulate(as.integer(group), nlevels(group)) > 0L)) group else droplevels(as.factor(group))
  K <- nlevels(g); n <- length(time)
  if (length(status) != n || length(group) != n) stop("time, status and group must have the same length", call. = FALSE)
  if (K < 2L) stop("group: at least two groups are needed", call. = FALSE)
  if (!is.null(strata) && length(strata) != n) stop("strata must have the same length as time", call. = FALSE)
  if (!is.numeric(status) && !is.logical(status)) stop("status must be numeric or logical, 0 for censored", call. = FALSE)
  st <- if (is.null(strata)) integer(n) else as.integer(as.factor(strata)) - 1L
  r <- .C("SX_gray", as.integer(n), as.double(time), as.integer(status), as.integer(g) - 1L, as.integer(K),
          as.integer(!is.null(strata)), as.integer(st), as.integer(cause), as.double(rho),
          stat = double(1), df = integer(1), p = double(1), score = double(K), var = double(K * K),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "gray_test")
  .sx_test(list(method = "Gray's test", cause = as.integer(cause), statistic = r$stat, df = r$df, p.value = r$p))
}

#' Kaplan-Meier estimate of the survival function
#'
#' @description
#' Estimates the probability of being free of the event over time, \eqn{S(t) = P(T > t)}, without
#' any model: one curve per group, with confidence intervals, the median survival time of every
#' group, and the log-rank test when there are groups.
#'
#' \strong{Use it when} there is one type of event and you want to describe survival or compare
#' groups. It is usually the first step of an analysis.
#' \strong{Use something else when}
#' \itemize{
#'   \item there are competing events: \code{\link{aj}}. One minus the Kaplan-Meier estimate that
#'     treats competing events as censored is \emph{not} the probability of the event and
#'     overestimates it;
#'   \item there is delayed entry (left truncation): \code{km()} does not handle it;
#'     \code{\link{hazard_np}} estimates the cumulative hazard with delayed entry;
#'   \item covariates must be adjusted for: \code{\link{cox}} or \code{\link{parsurv}}.
#' }
#' @param formula \code{Event(time, status) ~ 1} for one curve, or \code{Event(time, status) ~ group}
#'   for one curve per group; several variables on the right (\code{~ sex + stage}) give one curve
#'   per combination. \code{status} must be 0/1.
#' @param data a data frame. Rows with a missing time, status or group are removed.
#' @param level confidence level of the intervals (default 0.95).
#' @param band \code{"none"} (default), \code{"ep"} (equal precision) or \code{"hw"} (Hall-Wellner): a simultaneous
#'   confidence band for the survival curve of every group by multiplier resampling (Lin 1997; Dobler, Beyersmann and Pauly 2017;
#'   the method of \code{\link{aj}} for one event type, so that the band is one minus the band of the cumulative incidence).
#'   It is added to the curves as the columns \code{band.lower} and \code{band.upper}.
#' @param band_range \code{NULL} (from the first to the last event time; for \code{"ep"} further restricted as in \code{\link{aj}})
#'   or \code{c(from, to)}.
#' @param B,seed,rng resampling draws (at least 100), seed and generator (\code{"R"} or \code{"core"}) of \code{band}, as in
#'   \code{\link{aj}}; not used without \code{band}.
#' @details
#' \subsection{Estimator}{
#' \deqn{\hat S(t) = \prod_{t_j \le t} \left(1 - \frac{d_j}{Y_j}\right),}
#' with \eqn{d_j} the number of events and \eqn{Y_j} the number at risk at event time \eqn{t_j}
#' (Kaplan and Meier 1958). Its variance is Greenwood's (1926) formula; the confidence interval is
#' computed on the log scale, \eqn{\hat S \exp(\pm z\,se\{\log \hat S\})}, truncated at 1, the
#' default of \code{survival::survfit}.
#' }
#' \subsection{Median survival}{
#' The median is the first time at which \eqn{\hat S(t) \le 0.5}; its confidence limits are the first
#' times at which the lower and upper limits of the curve reach 0.5 (Brookmeyer and Crowley 1982).
#' A curve that differs from 0.5 only by rounding has reached 0.5. When it stays at exactly 0.5 for a while, the median is the
#' beginning of that interval; \code{survival::survfit} gives its midpoint.
#' When the curve does not fall to 0.5 during follow-up, the median is \code{NA}: report the
#' survival at fixed times instead.
#' }
#' @section Interpreting the result:
#' \itemize{
#'   \item \eqn{\hat S(t)} is the estimated proportion still free of the event at time \eqn{t}; it is
#'     valid when censoring is unrelated to the risk of the event.
#'   \item The curve is reliable only where enough subjects are at risk: the intervals widen at the
#'     end of follow-up. The risk table under \code{plot(fit)} shows the numbers at risk.
#'   \item The log-rank test in the print compares the whole curves; see \code{\link{logrank_test}}
#'     for when it can miss differences.
#' }
#' A sentence for a report: \emph{"Five-year survival was 62\% (95\% CI 55 to 70\%) in arm A and 48\%
#' (40 to 57\%) in arm B; median survival 6.8 and 4.9 years (log-rank p = 0.01)."}
#'
#' What the curve is not: \eqn{1 - \hat S(t)} is the probability of the event by \eqn{t} only when no
#' other event can prevent it; with competing events use \code{\link{aj}}. A difference between two
#' curves is not adjusted for covariates; use \code{\link{adjusted_risk}} for that.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{subjects censored at \eqn{t} have the same future risk as those still
#'     followed. It cannot be tested from the data; compare the baseline characteristics of subjects
#'     censored early with the others, and plot the follow-up (reverse Kaplan-Meier: \code{km()} with
#'     \code{1 - status}).}
#'   \item{One event type}{status 0/1. With several causes the estimate of "1 minus survival" is biased
#'     upwards; use \code{\link{aj}}.}
#'   \item{No delayed entry}{every subject is at risk from time 0. With late entry use
#'     \code{\link{hazard_np}} (cumulative hazard) or \code{\link{aj}} with \code{entry}.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{km() needs a 0/1 status; use aj() for competing risks}}{the status has values above 1.}
#'   \item{\code{this estimator does not support delayed entry (left truncation) yet}}{\code{Event()} has an
#'     \code{entry}; see Assumptions.}
#'   \item{\code{the left-hand side of the formula must be Event(time, status)}}{write the response with
#'     \code{\link{Event}}; \code{survival::Surv()} is not used by SurvX.}
#'   \item{\code{offset() is not supported in SurvX formulas}}{an offset has no meaning for a curve.}
#'   \item{\code{band: B must be a whole number >= 100}, \code{band_range must be NULL or two finite numbers}}{see
#'     \code{\link{aj}}.}
#'   \item{The median is \code{NA}}{the curve stays above 0.5 during follow-up; report the survival at
#'     fixed times (\code{summary(fit, times = )}) or the restricted mean (\code{\link{rmst}}).}
#' }
#' @section Works with:
#' \describe{
#'   \item{\code{print}, \code{summary}, \code{predict}, \code{plot}, \code{as.data.frame}}{see Value.}
#'   \item{\code{\link{logrank_test}}, \code{\link{rmst}}}{the tests and summaries of the same data (the
#'     log-rank test is already in the print).}
#'   \item{\code{\link{sx_references}(fit)}}{the sources of the estimator.}
#'   \item{Not meaningful}{\code{coef}, \code{vcov}, \code{logLik}, \code{AIC}, \code{residuals} and the
#'     prediction measures (\code{\link{assess}}, \code{\link{brier_score}}): a curve has no covariates and no
#'     likelihood; these stop with a message. Fit \code{\link{cox}} for a model.}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), on 81 data sets: survival at the event times and Greenwood standard errors
#' agree with \code{survival::survfit} to \eqn{4 \times 10^{-16}}, medians and their confidence limits
#' exactly, apart from a curve that stays at exactly 0.5 (see the details). In a Monte Carlo study (1000 replications, \eqn{n} = 200 to 1000) the 95\% intervals
#' covered 93.7 to 96.1\%. The simultaneous band (\code{band}) is the band of \code{aj()} for one event type (equal to one
#' minus it, to \eqn{10^{-12}}, in the tests; coverage under \code{\link{aj}}). Against \code{km.ci::km.ci} (log-transformed equal-precision and Hall-Wellner bands with an
#' analytic quantile; another transformation, so not equal) on 300 subjects the bands differ by at most 0.004 where the survival
#' is between 0.2 and 0.9, with widths 98\% of those of \code{km.ci} for both types.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{KMFit}. Slots: \code{curves} (a list with one data frame per group,
#' columns \code{time}, \code{n.risk}, \code{n.event}, \code{surv}, \code{se} (standard error of \code{surv}),
#' \code{lower}, \code{upper}), \code{counts} (per group: \code{n}, \code{events}, \code{median} with
#' \code{median.lower} and \code{median.upper}), \code{test} (the log-rank test) and \code{level}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)} \tab numbers, events, medians with intervals, log-rank test \cr
#'   \code{summary(fit, times = c(1, 3, 5))} \tab survival with intervals at chosen times \cr
#'   \code{predict(fit, times = c(1, 3, 5))} \tab the same values as a data frame, one block per group \cr
#'   \code{plot(fit, ...)} \tab survival curves with a risk table; arguments \code{conf.int},
#'     \code{risk.table}, \code{median}, \code{mark.times}, \code{percent}, \code{censor.marks}, \code{band} (the simultaneous band of \code{band =} as dotted lines), \code{legend}, \code{labels}, \code{col},
#'     \code{lty}, \code{lwd}, \code{xlim} and the usual graphical ones (see \code{\link{SurvX-methods}}); every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it (\code{main} is the
#'     earlier name of \code{title}); every curve ends at the last observed time of its group, with a cross at every censored time; the legend sits above the panel and every layer can be switched off \cr
#'   \code{as.data.frame(fit)} \tab all curves in one data frame with a \code{group} column \cr
#' }
#' @references
#' \emph{Estimator and variance:}
#' Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete observations. Journal of the
#'   American Statistical Association 53:457-481.
#' Greenwood M (1926). The natural duration of cancer. Reports on Public Health and Medical Subjects
#'   33:1-26.
#'
#' \emph{Median and its confidence interval:}
#' Brookmeyer R, Crowley J (1982). A confidence interval for the median survival time. Biometrics
#'   38:29-41.
#'
#' \emph{Log-rank test in the print:}
#' Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its
#'   consideration. Cancer Chemotherapy Reports 50:163-170.
#'
#' All references: \code{sx_references("km")}.
#' @seealso
#' \code{\link{aj}} (competing risks), \code{\link{logrank_test}}, \code{\link{rmst}},
#' \code{\link{hazard_np}}, \code{\link{cox}}, \code{\link{Event}}.
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
#' t <- rexp(n, ifelse(d$arm == "B", 0.15, 0.1)); cens <- runif(n, 2, 12)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#'
#' fit <- km(Event(time, status) ~ arm, d)
#' fit                                   # medians and the log-rank test
#' summary(fit, times = c(1, 3, 5))      # survival at 1, 3 and 5 years
#' plot(fit, median = TRUE)              # curves with a risk table
#' head(as.data.frame(fit))
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
km <- function(formula, data, level = 0.95, band = c("none", "ep", "hw"), band_range = NULL, B = 1000L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  band <- match.arg(band); rng <- match.arg(rng)
  if (!is.null(band_range) && (!is.numeric(band_range) || length(band_range) != 2L || anyNA(band_range) || any(!is.finite(band_range)) ||
                               band_range[1L] >= band_range[2L]))
    stop("band_range must be NULL or two finite numbers c(from, to) with from < to", call. = FALSE)
  if (band != "none" && (length(B) != 1L || !is.numeric(B) || !is.finite(B) || B < 100 || B != round(B)))
    stop("band: B must be a whole number >= 100 (the boundary value is a quantile of B resampled suprema)", call. = FALSE)
  f <- .sx_groups(formula, data, what = "this estimator")
  if (any(f$status > 1L)) stop("km() needs a 0/1 status; use aj() for competing risks", call. = FALSE)
  zq <- .zq(level)
  curves <- list(); levs <- levels(f$group); G <- length(levs)
  cn <- integer(G); ce <- integer(G); cm <- cl_ <- cu <- double(G)
  bs <- NULL; bq <- rep(NA_real_, G); brng <- matrix(NA_real_, G, 2L)
  for (gi in seq_len(G)) {
    lev <- levs[gi]
    i <- if (G == 1L) TRUE else f$group == lev
    n <- if (G == 1L) length(f$time) else sum(i)
    r <- .C("SX_km", as.integer(n), f$time[i], f$status[i], time = double(n), nrisk = double(n), nevent = double(n),
            surv = double(n), se = double(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "km")
    k <- seq_len(r$m)
    S <- r$surv[k]; se <- r$se[k]
    lim <- .C("SX_km_limits", length(S), as.double(S), as.double(se), as.double(zq), lower = double(length(S)),
              upper = double(length(S)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")   # interval on the log scale
    .sx_rc(lim$rc, "km")
    lo <- lim$lower; lo[is.nan(lo)] <- NA_real_; up <- lim$upper; up[is.nan(up)] <- NA_real_
    cv <- .df(list(time = r$time[k], n.risk = r$nrisk[k], n.event = r$nevent[k], surv = S, se = se, lower = lo, upper = up))
    if (band != "none") {   # the band of the survival curve is one minus the band of the cumulative incidence (no competing event)
      if (is.null(bs)) { bs <- .resolve_seed(seed, rng, need = TRUE); .sx_seed_used <- bs }
      sd_g <- .seed_plus(bs, gi - 1L)
      rb <- if (!any(f$status[i] == 1L)) NULL else .with_seed(sd_g, .C("SX_aj_band", as.integer(n), 0L, double(1), as.double(f$time[i]),
              as.integer(f$status[i]), 1L, match(band, c("ep", "hw")) - 1L, as.double(1 - level), .aj_band_c[1L], .aj_band_c[2L],
              if (is.null(band_range)) NaN else as.double(band_range[1L]), if (is.null(band_range)) NaN else as.double(band_range[2L]),
              as.integer(B), 0L, m = integer(1), time = double(n), F = double(n), sigma2 = double(n), lower = double(n), upper = double(n),
              q = double(1), range = double(2), sup = double(B), rc = integer(1), use_r = as.integer(!.seed_core(bs)),
              seed = as.double(sd_g), NAOK = TRUE, PACKAGE = "SurvX"))
      bl <- bu <- rep(NA_real_, nrow(cv))
      if (!is.null(rb) && rb$rc != -3L) {
        .sx_rc(rb$rc, "km")
        kk <- match(rb$time[seq_len(rb$m)], cv$time)
        bl[kk] <- 1 - rb$upper[seq_len(rb$m)]; bu[kk] <- 1 - rb$lower[seq_len(rb$m)]
        bq[gi] <- rb$q; brng[gi, ] <- rb$range
      }
      cv$band.lower <- bl; cv$band.upper <- bu
    }
    curves[[lev]] <- cv
    first <- function(v) {
      q <- .C("SX_first_below", length(v), as.double(cv$time), as.double(v), 0.5, out = double(1), rc = integer(1),
              NAOK = TRUE, PACKAGE = "SurvX")$out
      if (is.nan(q)) NA_real_ else q
    }
    cn[gi] <- n; ce[gi] <- sum(f$status[i])
    cm[gi] <- first(cv$surv); cl_[gi] <- first(cv$lower); cu[gi] <- first(cv$upper)
  }
  if (band != "none") attr(curves, "band") <- list(type = band, level = level, B = as.integer(B), q = stats::setNames(bq, levs), range = brng,
                                                    band_range = band_range)
  counts <- .df(list(group = levs, n = cn, events = ce, median = cm, median.lower = cl_, median.upper = cu))
  test <- if (nlevels(f$group) > 1L) logrank_test(f$time, f$status, f$group) else NULL
  KMFit(model_call = cl, settings = .sx_settings(), curves = curves, counts = counts, test = test, level = level, time = f$time, status = f$status, group = f$group)
}

#' Aalen-Johansen estimate of the cumulative incidence with competing risks
#'
#' @description
#' Estimates, without any model, the \emph{cumulative incidence} of every cause,
#' \eqn{F_k(t) = P(T \le t, \mathrm{cause} = k)}: the probability of having had event \eqn{k} by time
#' \eqn{t} when other events compete with it. One set of curves per group, with confidence intervals
#' and Gray's test for every cause when there are groups.
#'
#' \strong{Use it when} there are competing events (status 0 = censored, 1, 2, ... = causes) and you
#' want to describe the risk of each cause or compare groups. It replaces "1 minus Kaplan-Meier",
#' which treats competing events as censoring and overestimates the risk.
#' \strong{Use something else when} covariates must be adjusted for: \code{\link{fg}} or
#' \code{\link{directcif}} (cumulative incidence) and \code{\link{csc}} (cause-specific hazards).
#' @param formula \code{Event(time, status) ~ 1} or \code{Event(time, status) ~ group}; several
#'   variables on the right give one set of curves per combination. \code{status}: 0 = censored,
#'   1, 2, ..., K = cause. Delayed entry (\code{Event(time, status, entry = )}) is supported; Gray's test is then not
#'   given (no form with delayed entry has been published); use \code{test = "area"}.
#'   With entry a warning is given when fewer than 10 subjects are at risk at the first event time of a group: one event
#'   there can set the survival to zero for the rest of the follow-up, and the intervals are too narrow at the earliest
#'   times (coverage 0.90-0.93 in a Monte Carlo with left truncation).
#' @param data a data frame. Rows with a missing time, status or group are removed.
#' @param level confidence level of the intervals (default 0.95).
#' @param variance the form of the variance of the cumulative incidence: \code{"greenwood"} (default), the delta
#'   method with the binomial variance of the hazard increments, as \code{survival::survfit} without delayed entry and
#'   \code{mstate::probtrans(method = "greenwood")}; \code{"aalen"}, the delta method with the Aalen (Poisson)
#'   variance d / Y^2 of the increments; \code{"ij"}, the infinitesimal jackknife (the form of \code{survival::survfit}
#'   with delayed entry; identical to \code{"greenwood"} without entry).
#' @param test the test of equal cumulative incidence across groups: \code{"gray"} (default; Gray's test, not given
#'   with delayed entry) or \code{"area"}, the area-between-curves test with a wild bootstrap of
#'   \code{\link{area_test}} (two groups, one test per cause, delayed entry allowed), or \code{"pepe_mori"}, the test of
#'   Pepe and Mori (1993) of \code{\link{pepe_mori_test}} (two groups, one test per cause, no delayed entry), or \code{"ks"}, the
#'   Kolmogorov-Smirnov type test of Lin (1997) with the simultaneous band of the difference of the two cumulative incidences
#'   (two groups, one test per cause, delayed entry allowed; see Details).
#' @param band \code{"none"} (default), or a simultaneous confidence band for the cumulative incidence of every cause
#'   over a time range: \code{"ep"} (equal precision) or \code{"hw"} (Hall-Wellner), by multiplier resampling (see Details).
#'   The band is added to the curves as the columns \code{band.lower.k} and \code{band.upper.k} (missing outside the
#'   range); \code{\link{cif_plot}} does not draw it yet.
#' @param band_range \code{NULL} (the default range, see Details) or \code{c(from, to)}: the band is given only for the
#'   times in this interval, and the boundary value is the quantile of the supremum over it. With \code{test = "ks"} it is the
#'   interval of the supremum and of the band of the difference.
#' @param B,seed,rng resampling replications, seed and generator of \code{test = "area"} (see \code{\link{area_test}}),
#'   of \code{test = "ks"} and of \code{band}; with \code{band} or \code{test = "ks"}, \code{B} must be at least 100 (the default 1000 is usual). Not used otherwise.
#' @details
#' \subsection{Estimator}{
#' \deqn{\hat F_k(t) = \sum_{t_j \le t} \hat S(t_{j-1}) \frac{d_{kj}}{Y_j},}
#' with \eqn{\hat S} the Kaplan-Meier estimate of being free of all events, \eqn{d_{kj}} the number of
#' events of cause \eqn{k} and \eqn{Y_j} the number at risk at time \eqn{t_j} (Aalen and Johansen
#' 1978; Kalbfleisch and Prentice 2002, Section 8.2). At every time the cumulative incidences of all
#' causes and \eqn{\hat S} add up to one.
#' }
#' \subsection{Difference of two groups (\code{test = "ks"})}{
#' For two independent groups the processes of the two groups are resampled independently (Lin 1997, Section 2, two-sample
#' problem, weight \eqn{K = 1} as in the example of that paper). The statistic is
#' \eqn{Q = \sup_t |\hat F_k^{(1)}(t) - \hat F_k^{(2)}(t)|} over the event times of cause \eqn{k} at which both groups are under
#' observation, between the larger of the two smallest entry times (0 without entry) and the smaller of the two largest
#' times, or in \code{band_range}. The p-value is \eqn{(1 + r)/(B + 1)}, with \eqn{r} the number of the \code{B} resampled suprema
#' that are at least \eqn{Q}; the suprema are those of \eqn{|\tilde W^{(1)} - \tilde W^{(2)}|} (the exact form of the p-value is an extension of the test of Lin 1997, as for
#' \code{\link{area_test}}), and the band of the difference is \eqn{\hat F^{(1)} - \hat F^{(2)} \pm q}, with \eqn{q} the
#' \eqn{(1-\alpha)} quantile of the suprema, cut to [-1, 1]. The band is the attribute \code{"diff_band"} of \code{tests}
#' (a list with \code{level}, \code{B}, the boundary values \code{q}, the group names and the data frame \code{curves} with
#' columns \code{cause}, \code{time}, \code{diff}, \code{lower}, \code{upper}). The band has the same level as the intervals.
#' The printed column "band of the difference" is \eqn{q}: one value for all times. If \eqn{Q > q}, the band leaves out 0 at some time, that is, the
#' curves differ; if not, 0 is inside the band at every time. An interval for the difference at one chosen time is narrower as a rule.
#' }
#' \subsection{Simultaneous band}{
#' With \code{band}, the process \eqn{\sqrt{n}\{\hat F_k(t) - F_k(t)\}} is approximated by resampling: the martingale
#' increments of its representation are replaced by standard normal multipliers times the counting-process jumps of the
#' subjects, the data being kept fixed (Lin 1997; validity: Beyersmann, Di Termini and Pauly 2013; with delayed entry:
#' Dobler, Beyersmann and Pauly 2017). With \eqn{\phi(x) = \log\{-\log(1-x)\}} and a weight \eqn{g}, the boundary
#' value \eqn{q} is the \eqn{(1-\alpha)} quantile over the \code{B} draws of
#' \eqn{\sup_t |g(t)\phi'(\hat F_k(t))\tilde W(t)|}, and the band is
#' \eqn{1 - (1 - \hat F_k)^{\exp(\pm q / (\sqrt{n} |g|))}}. The weights are \eqn{g_1 = \log(1 - \hat F_k)/\hat\sigma}
#' (\code{"ep"}, equal precision) and \eqn{g_2 = \log(1 - \hat F_k)/(1 + \hat\sigma^2)} (\code{"hw"}, Hall-Wellner), with
#' \eqn{\hat\sigma^2 = n\,\widehat{var}(\hat F_k)/(1 - \hat F_k)^2}. The default range runs from the first to the last
#' event of the cause; for \code{"ep"} it is further restricted to the times with
#' \eqn{0.15 \le \hat\sigma^2/(1 + \hat\sigma^2) \le 0.85}. Lin (1997, Section 2) used 0.01 and 0.99; with those limits the
#' coverage in his own simulation setting was 86 to 88\% at \eqn{n} = 100 to 200, with 0.15 and 0.85 93 to 95\% (ADR-032). The integrand of the process is the
#' exact derivative of the Aalen-Johansen estimator with respect to the hazard increments (the same as in
#' \code{\link{area_test}}); in continuous time it is the integrand of Lin (1997), and with ties or few subjects at risk it
#' differs from the printed continuous form (an extension, checked by an independent implementation and by the coverage
#' study under Validation).
#' }
#' \subsection{Variance and intervals}{
#' Delta-method variance (Marubini and Valsecchi 1995, Section 10.3; Andersen et al. 1993, Section IV.4) in the form chosen by
#' \code{variance}: Greenwood, Aalen, or the infinitesimal jackknife. With delayed entry the risk set at \eqn{t} holds the subjects
#' with entry < \eqn{t} <= time. The confidence interval is
#' computed on the complementary log-log scale, \eqn{\hat F^{\exp(\pm z\,se / (\hat F \log \hat F))}},
#' which keeps it inside (0, 1) and behaves well for small incidences.
#' }
#' @section Interpreting the result:
#' \itemize{
#'   \item \eqn{\hat F_k(t)} is the estimated proportion of subjects who have had cause \eqn{k} by time
#'     \eqn{t}, in a population where the other causes also occur. It depends on the competing
#'     causes: if fewer patients die of other causes, more can have cause \eqn{k}.
#'   \item Gray's test in the print compares the cumulative incidence of each cause across groups
#'     (see \code{\link{gray_test}}).
#' }
#' A sentence for a report: \emph{"The 5-year cumulative incidence of relapse was 24\% (95\% CI 19 to
#' 30\%), and of death without relapse 11\% (8 to 15\%) (Aalen-Johansen estimator)."}
#'
#' What the curve is not: \eqn{\hat F_k(t)} is not the risk of cause \eqn{k} in a world without the
#' other causes (that quantity needs untestable assumptions); and a difference between groups is not
#' adjusted for covariates (use \code{\link{adjusted_risk}}). The column \code{surv} is the probability
#' of being free of every event, so \code{surv} plus all \code{cif.k} equals one.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{censoring is unrelated to the risk of every cause. It cannot be tested;
#'     compare early-censored subjects with the others.}
#'   \item{Delayed entry}{with \code{entry}, subjects entering at \eqn{t} have the same future risks as
#'     those already under observation (quasi-independent truncation). Small risk sets at the first event
#'     times make the curve unstable; the function warns (see Messages).}
#'   \item{Causes coded consistently}{status 1, ..., K for the causes and 0 for censoring; a cause that
#'     never occurs in the data gives a curve at zero.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{delayed entry: only n subject(s) at risk at the first event time}}{see the argument
#'     \code{formula}; start the analysis later (\code{\link{landmark}}) or report from a later time.}
#'   \item{\code{test = "area" needs exactly two groups}, \code{test = "pepe_mori" needs exactly two groups}}{the two
#'     tests compare two curves; Gray's test (default) takes several groups.}
#'   \item{\code{test = "pepe_mori" is not defined with delayed entry}}{use \code{test = "area"} or \code{test = "ks"}.}
#'   \item{\code{test = "ks" needs exactly two groups}, \code{test = "ks": B must be a whole number >= 100}}{the band of the
#'     difference is for two groups; the boundary value is a quantile of \code{B} suprema.}
#'   \item{missing test and band for a cause with \code{test = "ks"}}{nobody is under observation in one of the groups at any
#'     event time of the cause in the range.}
#'   \item{No Gray's test in the print}{the data have delayed entry: Gray's test has no published form
#'     with entry.}
#'   \item{\code{no events}}{the data contain no event of any cause.}
#'   \item{\code{band: B must be a whole number >= 100}, \code{band_range must be NULL or two finite numbers}}{the boundary
#'     value is a quantile of \code{B} suprema; give the interval as \code{c(from, to)} with \code{from < to}.}
#'   \item{band columns all missing for a cause}{no event of that cause in the group, or the estimate never lies strictly
#'     between 0 and 1 on the range; the band is not defined there.}
#' }
#' @section Works with:
#' \describe{
#'   \item{\code{print}, \code{summary}, \code{predict}, \code{plot}, \code{autoplot}, \code{as.data.frame}}{see Value.}
#'   \item{\code{\link{cif_plot}}, \code{\link{cif_data}}}{the curves of the fit, with options for the panels.}
#'   \item{\code{\link{gray_test}}, \code{\link{area_test}}, \code{\link{pepe_mori_test}},
#'     \code{\link{fixed_time_test}}}{tests between groups on the same data.}
#'   \item{\code{\link{rmtl}}, \code{\link{landmark}}}{the restricted mean time lost and the dynamic
#'     (landmark) version of the same estimator.}
#'   \item{\code{\link{sx_references}(fit)}}{the sources.}
#'   \item{Not meaningful}{\code{coef}, \code{vcov}, \code{logLik}, \code{residuals} and the prediction
#'     measures: a nonparametric curve has no covariates or likelihood; fit \code{\link{fg}} or
#'     \code{\link{csc}} for a model.}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), on 82 data sets: cumulative incidences agree with \code{cmprsk::cuminc} and
#' with the multi-state \code{survival::survfit} to \eqn{10^{-14}}, and Gray's statistics with
#' \code{cuminc} to \eqn{10^{-11}}. In the tests of \code{landmark()} (simulated data, with and without ties) the Greenwood
#' standard errors equal those of \code{survfit} (no entry) and of \code{mstate} (\code{"greenwood"} settings, with and without
#' entry) to \eqn{10^{-15}}, and \code{"ij"} equals those of \code{survfit} with delayed entry to \eqn{10^{-16}}. In a Monte Carlo study (1000 replications, \eqn{n} = 200
#' to 1000) the 95\% intervals covered 93.6 to 95.6\%. Simultaneous bands (\code{validation/aj_band}): equal to an
#' independent implementation of the process to \eqn{10^{-10}} given the boundary value, whose boundary values agree within
#' the Monte Carlo error; coverage over the whole range in the setting of Lin (1997) (1000 replications of 1000 draws,
#' \eqn{n} = 100 and 200, 43 and 24\% censoring): Hall-Wellner 93.8 to 95.4\%, equal precision with the default range
#' 93.2 to 95.2\% (with the limits 0.01 and 0.99 of Lin (1997): 86.5 to 88.2\% at \eqn{n} = 100 and 200, 92.5 to 92.8\% at 500); no oracle for the band of the cumulative incidence exists in the packages tried.
#' Band of the difference and test \code{"ks"} (\code{validation/aj_diff_band}): the statistic and the differences equal an independent implementation (own
#' Aalen-Johansen estimates and prefix sums of the printed coefficients) to \eqn{10^{-15}}, and its boundary value and p-value
#' agree within the Monte Carlo error; in a coverage study the 95\% band of the difference over the whole range covered 94.5 to 96.1\% and the size of the test was 3.8 to 5.3\%. No other package gives a band for a difference of cumulative incidences.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{AJFit}. Slots: \code{curves} (one data frame per group with columns
#' \code{time}, \code{surv}, and for every cause \eqn{k}: \code{cif.k}, \code{se.k}, \code{lower.k},
#' \code{upper.k}, and with \code{band} also \code{band.lower.k}, \code{band.upper.k}; the attribute \code{"band"} of
#' \code{curves} holds the type, the boundary values and the ranges), \code{counts} (numbers censored and per cause), \code{tests} (the test per
#' cause; with \code{test = "ks"} the attribute \code{"diff_band"} holds the band of the difference), \code{K} (number of causes), \code{level}, \code{entry} (or \code{NULL}) and \code{variance}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)} \tab counts and Gray's tests \cr
#'   \code{summary(fit, times = c(1, 3, 5))} \tab cumulative incidences with intervals at chosen
#'     times \cr
#'   \code{predict(fit, times = c(1, 3, 5))} \tab the same values as a data frame, one block per group \cr
#'   \code{plot(fit, ...)} \tab cumulative incidence curves (\code{\link{cif_plot}}): panels per cause,
#'     overlaid or stacked, with risk tables; the texts and layers are those of \code{cif_plot()} \cr
#'   \code{as.data.frame(fit)} \tab all curves in one data frame \cr
#' }
#' @references
#' \emph{Estimator:}
#' Aalen OO, Johansen S (1978). An empirical transition matrix for non-homogeneous Markov chains
#'   based on censored observations. Scandinavian Journal of Statistics 5:141-150.
#' Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed.
#'   Wiley, Section 8.2.
#'
#' \emph{Variance:}
#' Marubini E, Valsecchi MG (1995). Analysing Survival Data from Clinical Trials and Observational
#'   Studies. Wiley, Section 10.3.
#' Andersen PK, Borgan O, Gill RD, Keiding N (1993). Statistical Models Based on Counting Processes.
#'   Springer, Section IV.4.
#'
#' \emph{Gray's test in the print:}
#' Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing
#'   risk. Annals of Statistics 16:1141-1154.
#'
#' \emph{Why not 1 minus Kaplan-Meier:}
#' Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state
#'   models. Statistics in Medicine 26:2389-2430.
#'
#' \emph{Simultaneous bands:}
#' Lin DY (1997). Non-parametric inference for cumulative incidence functions in competing risks studies.
#'   Statistics in Medicine 16:901-910.
#' Beyersmann J, Di Termini S, Pauly M (2013). Weak convergence of the wild bootstrap for the Aalen-Johansen estimator of the
#'   cumulative incidence function of a competing risk. Scandinavian Journal of Statistics 40:387-402.
#' Dobler D, Beyersmann J, Pauly M (2017). Non-strange weird resampling for complex survival data. Biometrika 104:699-711.
#'
#' All references: \code{sx_references("aj")}.
#' @seealso
#' \code{\link{cif_plot}}, \code{\link{gray_test}}, \code{\link{fg}}, \code{\link{csc}},
#' \code{\link{km}}, \code{\link{Event}}.
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
#' t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1))   # relapse
#' t2 <- rexp(n, 0.04)                               # death without relapse
#' cens <- runif(n, 2, 10)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#'
#' fit <- aj(Event(time, status) ~ arm, d)
#' fit                                  # Gray's test for each cause
#' summary(fit, times = c(1, 3, 5))
#' plot(fit)
#'
#' # a Hall-Wellner band for the cumulative incidence of both causes
#' # (columns band.lower.k, band.upper.k)
#' fb <- aj(Event(time, status) ~ arm, d, band = "hw", B = 500, seed = 1, rng = "core")
#' fb
#' head(as.data.frame(fb)[, c("group", "time", "cif.1", "band.lower.1", "band.upper.1")])
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
aj <- function(formula, data, level = 0.95, variance = c("greenwood", "aalen", "ij"), test = c("gray", "area", "pepe_mori", "ks"),
               band = c("none", "ep", "hw"), band_range = NULL, B = 1000L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  variance <- match.arg(variance)
  test <- match.arg(test)
  band <- match.arg(band)
  if (!is.null(band_range) && (!is.numeric(band_range) || length(band_range) != 2L || anyNA(band_range) || any(!is.finite(band_range)) ||
                               band_range[1L] >= band_range[2L]))
    stop("band_range must be NULL or two finite numbers c(from, to) with from < to", call. = FALSE)
  if (band != "none" && (length(B) != 1L || !is.numeric(B) || !is.finite(B) || B < 100 || B != round(B)))
    stop("band: B must be a whole number >= 100 (the boundary value is a quantile of B resampled suprema)", call. = FALSE)
  f <- .sx_groups(formula, data, what = "this estimator", entry_ok = TRUE)
  if (test == "area" && nlevels(f$group) != 2L) stop("test = \"area\" needs exactly two groups", call. = FALSE)
  if (test == "pepe_mori" && nlevels(f$group) != 2L) stop("test = \"pepe_mori\" needs exactly two groups", call. = FALSE)
  if (test == "ks" && nlevels(f$group) != 2L) stop("test = \"ks\" needs exactly two groups", call. = FALSE)
  if (test == "ks" && (length(B) != 1L || !is.numeric(B) || !is.finite(B) || B < 100 || B != round(B)))
    stop("test = \"ks\": B must be a whole number >= 100 (the boundary value is a quantile of B resampled suprema)", call. = FALSE)
  if (test == "pepe_mori" && !is.null(f$entry))
    stop("test = \"pepe_mori\" is not defined with delayed entry (Pepe and Mori 1993 assume no left truncation); use test = \"area\"",
         call. = FALSE)
  .aj_build(f, level, cl, variance = variance, test = test, B = B, seed = seed, rng = match.arg(rng), band = band, band_range = band_range)
}

# the range of the equal-precision band in terms of sigma^2 / (1 + sigma^2): 0.15 and 0.85 (Lin 1997 used 0.01 and 0.99, which
# covers 86 to 88 % at n = 100 to 200); see ADR-032
.aj_band_c <- c(0.15, 0.85)

# the risk set at the first event time below which aj() warns under delayed entry
.aj_min_risk <- 10

# the Aalen-Johansen fit of prepared data f = list(time, status, group); shared by aj() and landmark()
.aj_build <- function(f, level, cl, K = max(f$status), variance = "greenwood", test = "gray", B = 1000L, seed = NULL, rng = "R",
                      band = "none", band_range = NULL) {
  if (K < 1L) stop("no events", call. = FALSE)
  zq <- .zq(level)
  curves <- list(); levs <- levels(f$group); G <- length(levs)
  cnt <- matrix(0L, G, K + 2L, dimnames = list(NULL, c("n", "censored", paste0("cause.", seq_len(K)))))
  for (gi in seq_len(G)) {
    lev <- levs[gi]
    i <- if (G == 1L) TRUE else f$group == lev
    n <- if (G == 1L) length(f$time) else sum(i)
    ent <- if (is.null(f$entry)) NULL else f$entry[i]
    r <- .C("SX_aj", as.integer(n), as.integer(!is.null(ent)), if (is.null(ent)) double(1) else ent, f$time[i], f$status[i],
            as.integer(K), match(variance, c("greenwood", "aalen", "ij")) - 1L, time = double(n), surv = double(n),
            cif = double(n * K), se = double(n * K), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "aj")
    m <- r$m; k <- seq_len(m)
    cif <- .matrix_rm(r$cif[seq_len(m * K)], m, K, list(NULL, paste0("cif.", seq_len(K))))
    se <- .matrix_rm(r$se[seq_len(m * K)], m, K, list(NULL, paste0("se.", seq_len(K))))
    ci <- .cif_interval(cif, se, zq)
    colnames(ci$lower) <- paste0("lower.", seq_len(K)); colnames(ci$upper) <- paste0("upper.", seq_len(K))
    curves[[lev]] <- .df(list(time = r$time[k], surv = r$surv[k], cif = cif, se = se, lower = ci$lower, upper = ci$upper))
    cnt[gi, ] <- c(n, tabulate(f$status[i] + 1L, K + 1L))
  }
  if (band != "none") {
    bs <- .resolve_seed(seed, rng, need = TRUE); .sx_seed_used <- bs
    qm <- rngm <- matrix(NA_real_, G, K, dimnames = list(levs, paste0("cause.", seq_len(K))))
    rng2 <- array(NA_real_, c(G, K, 2L))
    for (gi in seq_len(G)) {
      lev <- levs[gi]; i <- f$group == lev; cv <- curves[[lev]]; m <- nrow(cv)
      bl <- bu <- matrix(NA_real_, m, K, dimnames = list(NULL, NULL))
      for (j in seq_len(K)) {
        if (!any(f$status[i] == j)) next
        r <- .with_seed(.seed_plus(bs, (gi - 1L) * K + j - 1L), .C("SX_aj_band", as.integer(sum(i)), as.integer(!is.null(f$entry)),
               if (is.null(f$entry)) double(1) else as.double(f$entry[i]), as.double(f$time[i]), as.integer(f$status[i]), as.integer(j),
               match(band, c("ep", "hw")) - 1L, as.double(1 - level), .aj_band_c[1L], .aj_band_c[2L], if (is.null(band_range)) NaN else as.double(band_range[1L]),
               if (is.null(band_range)) NaN else as.double(band_range[2L]), as.integer(B), 0L, m = integer(1), time = double(sum(i)),
               F = double(sum(i)), sigma2 = double(sum(i)), lower = double(sum(i)), upper = double(sum(i)), q = double(1),
               range = double(2), sup = double(B), rc = integer(1), use_r = as.integer(!.seed_core(bs)),
               seed = as.double(.seed_plus(bs, (gi - 1L) * K + j - 1L)), NAOK = TRUE, PACKAGE = "SurvX"))
        if (r$rc == -3L) next      # no usable time for this cause in this group: the band stays NA
        .sx_rc(r$rc, "aj")
        k <- match(r$time[seq_len(r$m)], cv$time)
        bl[k, j] <- r$lower[seq_len(r$m)]; bu[k, j] <- r$upper[seq_len(r$m)]
        qm[gi, j] <- r$q; rng2[gi, j, ] <- r$range
      }
      colnames(bl) <- paste0("band.lower.", seq_len(K)); colnames(bu) <- paste0("band.upper.", seq_len(K))
      curves[[lev]] <- .df(c(as.list(cv), list(band.lower = bl, band.upper = bu)))
    }
    attr(curves, "band") <- list(type = band, level = level, B = as.integer(B), q = qm, range = rng2, band_range = band_range)
  }
  counts <- .df(list(group = levs, counts = cnt))
  # delayed entry: with a tiny risk set at the first event time one event can set the survival to zero for the rest of the
  # follow-up (rare samples with a cumulative incidence near 1) and the intervals are too narrow there
  if (!is.null(f$entry)) for (lev in levs) {
    i <- f$group == lev; t1 <- curves[[lev]]$time[1L]
    if (is.na(t1)) next
    y <- .sx_ew("sub", .sx_n_at_risk(f$time[i], t1), .sx_n_at_risk(f$entry[i], t1))
    if (.sx_cmp("lt", y, .aj_min_risk))
      warning("delayed entry: only ", format(y), " subject(s) at risk at the first event time", if (G > 1L) paste0(" in group ", lev),
              "; the estimates and intervals are unstable at the earliest times (consider a later start with a landmark)", call. = FALSE)
  }
  tests <- NULL
  if (test == "area" && nlevels(f$group) == 2L) {
    # area-between-curves test per cause (works with delayed entry); one seed stream per cause. An interval on which
    # a group has nobody under observation gives NA for that cause.
    seed <- .resolve_seed(seed, rng, need = TRUE); .sx_seed_used <- seed
    st <- rep(NA_real_, K); pv <- rep(NA_real_, K)
    for (j in seq_len(K)) {
      a <- tryCatch(area_test(f$time, f$status, f$group, cause = j, entry = f$entry, B = B, seed = .seed_plus(seed, j - 1L),
                              rng = rng, timefix = FALSE), error = function(e) NULL)
      if (!is.null(a)) { st[j] <- a$statistic; pv[j] <- a$p.value }
    }
    tests <- .df(list(cause = seq_len(K), statistic = st, df = rep(NA_integer_, K), p.value = pv))
    attr(tests, "method") <- "area"
  } else if (test == "ks" && nlevels(f$group) == 2L) {
    # Kolmogorov-Smirnov type test and band of the difference of the two cumulative incidences (Lin 1997); one seed stream per
    # cause. A cause with no usable time (nobody under observation at its event times) gives NA and no band rows.
    seed <- .resolve_seed(seed, rng, need = TRUE); .sx_seed_used <- seed
    st <- rep(NA_real_, K); pv <- rep(NA_real_, K); qq <- rep(NA_real_, K); bl <- list()
    g01 <- as.integer(f$group) - 1L; n <- length(f$time)
    for (j in seq_len(K)) {
      sj <- .seed_plus(seed, j - 1L)
      r <- .with_seed(sj, .C("SX_aj_diff_band", as.integer(n), as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry),
             as.double(f$time), as.integer(f$status), g01, as.integer(j), if (is.null(band_range)) NaN else as.double(band_range[1L]),
             if (is.null(band_range)) NaN else as.double(band_range[2L]), as.double(1 - level), as.integer(B), 0L, m = integer(1),
             time = double(n), diff = double(n), lower = double(n), upper = double(n), stat = double(1), p = double(1), q = double(1),
             range = double(2), sup = double(B), rc = integer(1), use_r = as.integer(!.seed_core(seed)), seed = as.double(sj),
             NAOK = TRUE, PACKAGE = "SurvX"))
      if (r$rc == -3L) next
      .sx_rc(r$rc, "aj")
      k <- seq_len(r$m)
      st[j] <- r$stat; pv[j] <- r$p; qq[j] <- r$q
      bl[[length(bl) + 1L]] <- data.frame(cause = j, time = r$time[k], diff = r$diff[k], lower = r$lower[k], upper = r$upper[k])
    }
    tests <- .df(list(cause = seq_len(K), statistic = st, df = rep(NA_integer_, K), p.value = pv))
    attr(tests, "method") <- "ks"
    attr(tests, "diff_band") <- list(level = level, B = as.integer(B), q = stats::setNames(qq, paste0("cause.", seq_len(K))),
                                     groups = levs, curves = if (length(bl)) do.call(rbind, bl) else NULL)
  } else if (test == "pepe_mori" && nlevels(f$group) == 2L && is.null(f$entry)) {
    # Pepe and Mori (1993) test of the cumulative incidence of each cause (default weight and tau of pepe_mori_test())
    st <- rep(NA_real_, K); pv <- rep(NA_real_, K)
    for (j in seq_len(K)) {
      a <- tryCatch(pepe_mori_test(f$time, f$status, f$group, cause = j, timefix = FALSE), error = function(e) NULL)
      if (!is.null(a)) { st[j] <- a$statistic; pv[j] <- a$p.value }
    }
    tests <- .df(list(cause = seq_len(K), statistic = st, df = rep(1L, K), p.value = pv))
    attr(tests, "method") <- "pepe_mori"
  } else if (nlevels(f$group) > 1L && is.null(f$entry)) {   # Gray's test is not defined here with delayed entry
    # one row per cause; the table is built once (a data.frame() per row and rbind() took longer than
    # the tests themselves on small data)
    st <- rep(NA_real_, K); dfs <- rep(NA_integer_, K); pv <- rep(NA_real_, K)
    for (j in seq_len(K)) {
      # the times come from Event(), which already applied (or, with timefix = FALSE, skipped) the
      # rounding rule: not applied a second time here
      g <- tryCatch(gray_test(f$time, f$status, f$group, cause = j, timefix = FALSE), error = function(e) NULL)
      if (!is.null(g)) { st[j] <- g$statistic; dfs[j] <- as.integer(g$df); pv[j] <- g$p.value }
    }
    tests <- .df(list(cause = seq_len(K), statistic = st, df = dfs, p.value = pv))
  }
  AJFit(model_call = cl, settings = .sx_settings(), curves = curves, K = as.integer(K), counts = counts, tests = tests, level = level,
        time = f$time, status = f$status, group = f$group, entry = f$entry, variance = variance)
}

#' Restricted mean survival time
#'
#' @description
#' The restricted mean survival time (RMST) up to a horizon \eqn{\tau}: the expected time lived
#' without the event during the first \eqn{\tau} units of follow-up, estimated by the area under the
#' Kaplan-Meier curve on \eqn{[0, \tau]}, with its standard error.
#'
#' \strong{Use it when} an effect measure is wanted that does not need proportional hazards and is
#' easy to communicate ("on average, patients on the new treatment lived 2.1 months longer during
#' the first 5 years"), in particular when the survival curves cross.
#' \strong{Use something else when} there are competing events (the restricted mean time lost to a
#' cause, the area under its cumulative incidence: \code{\link{rmtl}}), there is delayed entry
#' (\code{\link{rmtl}} with status 0/1 gives \eqn{\tau} minus the RMST and accepts \code{entry}), two groups
#' are to be compared with a test (\code{\link{rmtl_test}}), or covariates must be adjusted for
#' (\code{predict(fit, newdata, type = "rmst")} of \code{\link{parsurv}}, or the pseudo-observation
#' regression \code{\link{pseudo_glm}}).
#' @param time follow-up time.
#' @param status 0 = censored, 1 = event.
#' @param tau the horizon, in the unit of \code{time}. Choose it before looking at the results (a
#'   clinically meaningful time such as 5 years), and not beyond the follow-up of the data: beyond
#'   the last observed time the Kaplan-Meier curve is not estimated, and when the last time is
#'   censored the area is extended with the last value of the curve.
#' @details
#' \deqn{\widehat{RMST}(\tau) = \int_0^\tau \hat S(t)\,dt = \sum_j \hat S(t_{j-1})(t_j - t_{j-1}),}
#' summed over the event times up to \eqn{\tau} (Irwin 1949). The variance is the Greenwood-type
#' estimator \eqn{\sum_j A_j^2 d_j / \{Y_j (Y_j - d_j)\}} with \eqn{A_j = \int_{t_j}^\tau \hat S(t)dt}
#' (Klein and Moeschberger 2003, Section 4.5), the one of \code{survival::survfit(..., rmean = tau)}.
#' For two groups, the difference of the RMSTs has standard error
#' \eqn{\sqrt{se_1^2 + se_2^2}} (independent groups); see the example.
#' @section Interpreting the result:
#' An RMST of 3.8 years with \eqn{\tau} = 5 years means that, on average, a patient lived 3.8 of the
#' first 5 years without the event (and lost 1.2 years to it). The difference between two groups is
#' in time units, the same at every point of the curve, and needs no proportional hazards (Royston
#' and Parmar 2013). Always state \eqn{\tau} together with the result.
#'
#' A sentence for a report: \emph{"Over 5 years, the restricted mean survival time was 3.8 years
#' (95\% CI 3.5 to 4.1) with the new treatment and 3.2 years (2.9 to 3.5) with the standard; difference
#' 0.6 years (0.2 to 1.0)."}
#'
#' What it is not: the RMST is not the median or the mean survival time (the mean is not estimable when
#' follow-up ends before every subject has the event); it changes with \eqn{\tau}.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{as for \code{\link{km}}.}
#'   \item{Enough follow-up up to \eqn{\tau}}{check with \code{km()} that subjects are still at risk at
#'     \eqn{\tau} in every group; with few at risk the tail of the area is unstable.}
#'   \item{\eqn{\tau} fixed in advance}{choosing \eqn{\tau} after looking at the curves makes the p-value
#'     too small.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{rmst: times must be finite and non-negative, and tau a positive finite number}}{check
#'     \code{time} for missing or negative values and \code{tau}.}
#'   \item{\code{rmst: time and status differ in length}}{the two vectors must describe the same subjects.}
#'   \item{\code{rmst: tau must be a single number}}{one call per horizon; \code{\link{rmtl}} takes
#'     several horizons at once.}
#' }
#' @section Works with:
#' The result is a named numeric vector (\code{rmst}, \code{se}); it is not a model object. For groups,
#' tests and several horizons with their covariance use \code{\link{rmtl}} and \code{\link{rmtl_test}};
#' for the curve itself \code{\link{km}}.
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}): the RMST agrees with \code{survival::survfit(..., rmean = tau)} to
#' \eqn{5 \times 10^{-12}} and with \code{survRM2::rmst2} to \eqn{2 \times 10^{-15}}, its standard error
#' with \code{survfit} to \eqn{2 \times 10^{-14}}, on 81 data sets. In a Monte Carlo study (1000
#' replications, \eqn{n} = 200 to 1000) the standard error matched the empirical standard deviation
#' (ratio 0.99 to 1.03) and the 95\% intervals covered 94.9 to 95.3\%.
#' @return
#' A named numeric vector: \code{rmst} (the estimate) and \code{se} (its standard error).
#' @references
#' \emph{Restricted mean:}
#' Irwin JO (1949). The standard error of an estimate of expectation of life, with special reference
#'   to expectation of tumourless life in experiments with mice. Journal of Hygiene 47:188-189.
#' Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative to the hazard ratio
#'   for the design and analysis of randomized trials with a time-to-event outcome. BMC Medical
#'   Research Methodology 13:152.
#'
#' \emph{Variance:}
#' Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data,
#'   2nd ed. Springer, Section 4.5.
#'
#' All references: \code{sx_references("rmst")}.
#' @seealso
#' \code{\link{km}} (the curve whose area this is), \code{\link{logrank_test}}.
#' @examples
#' set.seed(1)
#' n <- 300
#' arm <- rep(c("standard", "new"), each = n / 2)
#' t <- rexp(n, ifelse(arm == "new", 0.15, 0.22)); cens <- runif(n, 2, 8)
#' time <- pmin(t, cens); status <- as.integer(t <= cens)
#'
#' ## RMST over the first 5 years in each arm
#' a <- rmst(time[arm == "new"], status[arm == "new"], tau = 5)
#' b <- rmst(time[arm == "standard"], status[arm == "standard"], tau = 5)
#' rbind(new = a, standard = b)
#'
#' ## difference with a 95% confidence interval
#' diff <- a[["rmst"]] - b[["rmst"]]
#' se <- sqrt(a[["se"]]^2 + b[["se"]]^2)
#' c(difference = diff, lower = diff - 1.96 * se, upper = diff + 1.96 * se)
#' @export
rmst <- function(time, status, tau) {
  .sx_check_args()
  n <- length(time)
  if (length(status) != n) stop("rmst: time and status differ in length", call. = FALSE)
  if (!is.numeric(tau) || length(tau) != 1L) stop("rmst: tau must be a single number (the horizon)", call. = FALSE)
  r <- .C("SX_rmst", as.integer(n), as.double(time), as.integer(status > 0), as.double(tau), mean = double(1), se = double(1),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -2L) stop("rmst: times must be finite and non-negative, and tau a positive finite number", call. = FALSE)
  .sx_rc(r$rc, "rmst")
  c(rmst = r$mean, se = r$se)
}

