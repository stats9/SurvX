#' Separable direct and indirect effects for competing events
#'
#' @description
#' Estimates the separable effects of a binary treatment on an event of interest in the presence of a
#' competing event (Stensrud et al. 2020; Stensrud et al. 2021). The treatment \eqn{A} is thought of as
#' two components: \eqn{A_Y}, which acts on the event of interest only, and \eqn{A_D}, which acts on the
#' competing event only. The function estimates the cumulative incidence of the event of interest
#' \eqn{\Pr(Y_k^{a_Y, a_D} = 1)} under the four combinations of the two components, at the end of each
#' interval of a discrete-time grid, and from them the separable direct effect (the effect of
#' \eqn{A_Y} with \eqn{A_D} held fixed), the separable indirect effect (the effect of \eqn{A_D} with
#' \eqn{A_Y} held fixed) and the total effect, which is the sum of one direct and one indirect effect.
#'
#' \strong{Use it when} a treatment changes the risk of a competing event (for example death from other
#' causes) and the question is how much of its effect on the event of interest acts through its effect
#' on the competing event. The cumulative incidence by arm (\code{\link{aj}}, \code{\link{adjusted_risk}})
#' answers "what is the total effect"; the separable effects split it.
#'
#' \strong{Use something else when} the components cannot be described as two real or hypothetical
#' treatments: the separable effects are then not defined. For the total effect alone use
#' \code{\link{adjusted_risk}}.
#' @param formula \code{Event(time, status) ~ covariates}: \code{status} is 0 for censored, \code{cause}
#'   for the event of interest and any other positive value for the competing event (all other causes
#'   are pooled into one competing event). The covariates \eqn{L} are measured at baseline and are
#'   the common causes of the two events (and of treatment and the events). Terms may contain the
#'   treatment and the interval index \code{k} (for example \code{trt:k}, a treatment effect that changes
#'   with time, as in the example of Stensrud et al. 2020, sec. 6.2). A treatment that is a factor or text
#'   enters the models as the 0/1 variable \eqn{a}.
#' @param data a data frame with one row per subject.
#' @param treatment the name of the treatment variable (a column of \code{data}) with exactly two
#'   values; the first level (as \code{factor()} orders it, or the smaller value) is the reference,
#'   \eqn{a = 0}.
#' @param breaks the end points of the intervals of the discrete-time grid, starting at 0: interval
#'   \eqn{k} (\eqn{k = 0, 1, \ldots}) is \code{(breaks[k + 1], breaks[k + 2]]}. Required: the estimates
#'   depend on the grid and no default is given in the sources. An event at an end point belongs to the
#'   interval that ends there; a subject censored exactly at an end point was followed through that
#'   interval and is censored in the next one. Follow-up beyond the last break is not used.
#' @param times the times at which the estimates and effects are printed; values of \code{breaks}.
#'   Default: four end points of the grid spread over follow-up. The estimates at every end point are in
#'   \code{as.data.frame(x, "curve")}.
#' @param cause the value of \code{status} of the event of interest.
#' @param method \code{"gformula"} (default): the parametric g-formula of Stensrud et al. (2020), eq. (10),
#'   with pooled logistic hazards of the two events. \code{"ipw_d"}: the weighted estimator with weights
#'   from the hazard of the competing event (eq. (11)). \code{"ipw_y"}: the weighted estimator with
#'   weights from the hazard of the event of interest (eq. (12)). \code{"all"}: the three side by side.
#' @param randomized \code{TRUE} when the treatment was randomised: the weighted estimators are then exactly
#'   those of the sources. \code{FALSE} (default): the weighted estimators also use inverse probability of
#'   treatment weights from a logistic model of the treatment (see Details). Not used by \code{"gformula"}.
#' @param ps_formula the treatment model of the weighted estimators when \code{randomized = FALSE}:
#'   \code{treatment ~ covariates}. Default: the treatment on the terms of \code{formula} that contain
#'   neither the treatment nor \code{k}.
#' @param time_terms a one-sided formula in \code{k}, the interval index: the time function of the
#'   pooled logistic hazards. Default \code{~ poly(k, 3)}, the cubic polynomial of the example of the
#'   source (at least 4 intervals); \code{~ factor(k)} gives one intercept per interval, \code{~ 1} a constant hazard.
#' @param censoring the model of the censoring hazard of the weighted estimators (a one-sided formula, pooled
#'   logistic with \code{time_terms} added). Default: the terms of the hazard models. Not used when no
#'   subject is censored or by \code{"gformula"}.
#' @param weights optional case weights, one per row of \code{data} (frequency weights: a subject with
#'   weight 2 counts as two subjects); with \code{id}, the same value on every row of a subject.
#' @param id the name of the subject identifier (a column of \code{data}) for covariates that change over
#'   follow-up: \code{data} then has several rows per subject in counting-process form,
#'   \code{Event(stop, status, entry = start)}, with contiguous intervals \code{(start, stop]} starting at 0,
#'   the covariate values in force on each interval, and \code{status} 0 on every row but the last. The
#'   hazards of interval \eqn{k} use the covariates in force at its start. Only the weighted estimators are
#'   available then (see Details).
#' @param sensitivity \code{NULL} (default), or the bias function \eqn{t_k(\bar l_k, a_Y)} of the sensitivity
#'   analysis of Stensrud et al. (2021, sec. 7.3) for \code{"ipw_y"}: one number (the same \eqn{t} for every
#'   subject and interval) or a \code{function(k, a_y, data)} that returns \eqn{t} for every row of \code{data}
#'   (one row per subject and interval, with the covariates in force at the start of interval \code{k}; \code{a_y}
#'   is 0 or 1). See Details.
#' @param B number of bootstrap samples for the intervals; 0 for point estimates only.
#' @param level confidence level.
#' @param seed,rng seed and random number generator of the bootstrap (see \code{\link{adjusted_risk}}).
#' @details
#' \subsection{Estimators}{
#' The data are laid out in person-intervals (Stensrud et al. 2021, Appendix E): in each interval
#' censoring comes first, then the competing event \eqn{D}, then the event of interest \eqn{Y}.
#' The discrete hazards of \eqn{Y} (among those free of both events and uncensored) and of \eqn{D}
#' (among those uncensored and free of both events) are pooled logistic regressions on
#' \code{time_terms}, the treatment and the covariates. The g-formula (Stensrud et al. 2020, eq. (10))
#' averages over the subjects
#' \deqn{\sum_{s \le k} h_Y(s; a_Y, l)\, \prod_{j \le s}\{1 - h_D(j; a_D, l)\} \prod_{j < s}\{1 - h_Y(j; a_Y, l)\},}
#' with \eqn{h_Y} evaluated at \eqn{A = a_Y} and \eqn{h_D} at \eqn{A = a_D}. The weighted estimators
#' (eq. (11) and (12); Stensrud et al. 2021, sec. 7) average over the subjects of one arm the indicator of
#' the event of interest, weighted by the inverse of the probability of remaining uncensored and by a ratio
#' of hazards of the competing event (\code{"ipw_d"}, the subjects of arm \eqn{a_Y}) or of the event of
#' interest (\code{"ipw_y"}, the subjects of arm \eqn{a_D}). The three estimators rest on different
#' models; \code{method = "all"} shows whether they agree.
#' }
#' \subsection{Treatment weights}{
#' The weighted estimators of the sources average over one treatment arm and assume a randomised
#' treatment. With \code{randomized = FALSE} subject \eqn{i} of arm \eqn{a} also gets the weight
#' \eqn{1/\Pr(A = a \mid L_i)} from a logistic model of the treatment, normalised within the arm (Robins,
#' Hernan and Brumback 2000). This is an extension of the estimators of the sources (decision of
#' 2026-12-02, ADR-023), checked by a simulation with known truth: without the treatment weights the
#' weighted estimators are biased when the treatment depends on the covariates, with them they are not.
#' With a randomised treatment the treatment weights are near 1 and cost a little precision, so
#' \code{randomized = TRUE} is preferable there. The g-formula needs no treatment model.
#' }
#' \subsection{Covariates that change over follow-up}{
#' With \code{id}, the hazards of the two events and of censoring are conditional on the covariates in force
#' at the start of each interval. The g-formula then needs models of the distribution of these covariates
#' (Stensrud et al. 2021, eq. (20)) and is not provided. The weighted estimators are the simplified
#' estimators of Stensrud et al. (2021, sec. 7.1): \code{"ipw_d"} assumes that the component \eqn{A_D} does
#' not affect the time-varying covariates (all of them are in \eqn{L_Y}; \eqn{A_D} partial isolation), and
#' \code{"ipw_y"} that the component \eqn{A_Y} does not affect them (all of them are in \eqn{L_D}; \eqn{A_Y}
#' partial isolation). The choice is a statement about the mechanism of the treatment and cannot be checked
#' from the data; \code{method = "all"} gives both. The treatment model of \code{randomized = FALSE} uses the
#' baseline covariates (the first row of each subject).
#' }
#' \subsection{Sensitivity analysis}{
#' The dismissible component condition for the event of interest (Stensrud et al. 2021, condition (14)) fails when
#' an unmeasured variable affects both the event of interest and the competing event or the covariates. Its
#' violation is described by
#' \deqn{t_k(\bar l_k, a_Y) = \Pr(Y_{k+1} = 1 \mid \ldots, \bar L_k = \bar l_k; a_Y, a_D = 0) -
#'   \Pr(Y_{k+1} = 1 \mid \ldots, \bar L_k = \bar l_k; a_Y, a_D = 1),}
#' the difference between the hazards of the event of interest under the two values of the component
#' \eqn{A_D}, which is 0 when the condition holds. Given \eqn{t}, the hazard of the event of interest under
#' \eqn{(a_Y, a_D)}, \eqn{a_Y \ne a_D}, is the hazard in arm \eqn{a_Y} plus \eqn{(-1)^{a_D} t_k}, and
#' \code{"ipw_y"} uses it in the event and in the survival factors of its weight (eq. (26)). The weight printed in
#' the source carries the opposite sign of \eqn{t} in the survival factor and the index \eqn{k + 1}; the form used
#' here follows from the definition of \eqn{t} and is exact in an enumeration with known \eqn{t}, while the printed
#' form is not (decision of 2026-12-02, ADR-024; \code{validation/separable/sensitivity_check.R}). It assumes, as the
#' source, partial isolation of \eqn{A_Y} and the other dismissible component conditions. The observed
#' combinations do not change. A sensitivity analysis repeats the fit over a range of values of \eqn{t} (see the
#' examples); a value that makes an adjusted hazard leave \eqn{[0, 1]} is refused.
#' }
#' \subsection{Intervals}{
#' Percentile bootstrap intervals (Efron and Tibshirani 1993), as in both sources: the subjects are
#' resampled and every model is refitted. Samples in which a model cannot be fitted (for example no event
#' in one arm) are skipped and counted.
#' }
#' @section Assumptions:
#' \describe{
#'   \item{Dismissible component conditions}{the component \eqn{A_Y} acts on the event of interest only
#'     and \eqn{A_D} on the competing event only, given the covariates (Stensrud et al. 2020, sec. 5.2).
#'     This cannot be checked in a two-arm study; it is a statement about the mechanism of the treatment.}
#'   \item{Full isolation}{the two components exist, at least as hypothetical treatments, and could be
#'     given in the four combinations.}
#'   \item{Exchangeability and positivity}{\eqn{L} contains the common causes of treatment and the events
#'     and of the two events; every subject could have received either treatment (the treatment weights
#'     and the predicted treatment probabilities are shown).}
#'   \item{Correct models}{the pooled logistic hazards (all methods), the censoring model (weighted
#'     methods) and the treatment model (weighted methods with \code{randomized = FALSE}).}
#'   \item{Time-varying covariates}{with \code{id}, partial isolation of one component (see Details).}
#' }
#' The function warns about checkable problems only: predicted treatment probabilities near 0 or 1,
#' very large weights, intervals of the grid with no subject at risk.
#' @section Interpreting the result:
#' \itemize{
#'   \item \code{x@estimates}: \code{risk} is the cumulative incidence of the event of interest by \code{time} if every subject
#'     had received the component \eqn{A_Y = a_Y} and the component \eqn{A_D = a_D}. The rows \eqn{(0, 0)} and \eqn{(1, 1)}
#'     are the two arms of the trial; \eqn{(1, 0)} and \eqn{(0, 1)} are the hypothetical combinations.
#'   \item The \strong{separable direct effect} (\eqn{A_Y} changed, \eqn{A_D} fixed) is the part of the effect that acts on
#'     the event of interest itself; the \strong{separable indirect effect} (\eqn{A_D} changed, \eqn{A_Y} fixed) is the part
#'     that acts through the competing event. A direct effect of -0.05 at 24 months means 5 percentage points fewer events of
#'     interest by 24 months from the component acting on that event alone.
#'   \item The total effect is the sum of one direct and one indirect effect (two decompositions exist; both are printed).
#'   \item With \code{method = "all"} the three estimators rest on different models; agreement between them is reassuring,
#'     disagreement points to a misspecified model.
#' }
#' A sentence for a report: \emph{"By 24 months the separable direct effect of the treatment on cancer death was -4.1
#' percentage points (95\% bootstrap CI -7.0 to -1.3) and the indirect effect through death from other causes +0.8 points
#' (-0.2 to 1.9)."}
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{breaks: give the end points of the intervals ...}}{the grid is required; choose intervals that match the
#'     time unit of the data (months, for example).}
#'   \item{\code{some predicted treatment probabilities are near 0 or 1}}{positivity problem: some covariate patterns
#'     receive almost always one treatment; the weighted estimators are unstable there.}
#'   \item{\code{the largest weight of a weighted estimator is ...}}{very large weights; consider a coarser grid or a
#'     simpler censoring model, and compare with the g-formula.}
#'   \item{\code{no subject with ... has the competing event within the grid}}{an arm without events of one kind: the hazard is
#'     estimated as 0 there and the effects that rest on it mean nothing; \code{"ipw_y"} needs events of interest in both arms and stops.}
#'   \item{\code{no subject is followed in ...}}{intervals of the grid after the end of follow-up; shorten \code{breaks}.}
#'   \item{\code{with id, the rows of each subject must be contiguous intervals (start, stop]}}{counting-process data must
#'     start at 0 and have no gaps.}
#'   \item{\code{the treatment must be the same on every row of a subject}}{the treatment is a baseline treatment.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame(x, what)}, \code{plot} and \code{autoplot} (\code{method}, \code{interval}, \code{col}, \code{lty}, \code{lwd}, \code{legend} and the texts), \code{report},
#'     \code{\link{sx_references}(x)}.}
#'   \item{Refused, with a message}{\code{coef}, \code{vcov}, \code{predict}, \code{residuals}, \code{\link{estimates}} and the
#'     prediction measures (\code{\link{assess}}): the result is a set of population-average cumulative incidences, not a
#'     model or a prediction for each subject.}
#' }
#' @section Validation:
#' The core computation agrees with an independent implementation in plain R (\code{glm()} for the
#' hazards and the treatment model) to 4.3e-11, frequency weights equal repeated subjects, and a
#' simulation with known truth shows no bias of the g-formula and of the treatment-weighted estimators
#' (\code{validation/separable/}). No other package implements these
#' estimators. Data with a known truth of the separable effects, in discrete or continuous time, are generated by
#' \code{\link{sim_surv}} with its argument \code{separable}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXSeparable}: \code{x@estimates} (method, a_y, a_d, time, risk,
#'   se, lower, upper at every end point of the grid), \code{x@effects} (method, effect, contrast, time,
#'   difference, se, lower, upper, ratio, ratio_lower, ratio_upper), \code{x@coefficients} (the hazard,
#'   censoring and treatment models) and \code{x@diagnostics}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(x)}, \code{summary(x)} \tab estimates, effects, assumptions \cr
#'   \code{plot(x)}, \code{autoplot(x)} \tab cumulative incidence under the four combinations with pointwise bands (\code{interval}), one panel for each \code{method}; \code{legend}, \code{col}, \code{lwd};
#'     the five texts \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} are the package text, a string or \code{NULL} \cr
#'   \code{as.data.frame(x, what)} \tab \code{"risk"}, \code{"effect"} or \code{"curve"} \cr
#'   \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file}: tables, figure, methods, assumptions, references \cr
#'   \code{\link{sx_references}(x)} \tab the references of the methods \cr
#' }
#' @references
#' Stensrud MJ, Young JG, Didelez V, Robins JM, Hernan MA (2020). Separable effects for causal inference
#' in the presence of competing events. J Am Stat Assoc, doi:10.1080/01621459.2020.1765783.
#'
#' Stensrud MJ, Hernan MA, Tchetgen Tchetgen EJ, Robins JM, Didelez V, Young JG (2021). A generalized
#' theory of separable effects in competing event settings. Lifetime Data Anal 27:588-631.
#'
#' Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in
#' epidemiology. Epidemiology 11:550-560.
#'
#' Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall.
#'
#' All references: \code{sx_references("separable_effects")}.
#' @seealso \code{\link{adjusted_risk}} (total effect), \code{\link{aj}}, \code{\link{csc}}, \code{\link{sim_surv}}.
#' @examples
#' set.seed(3)
#' n <- 600
#' age <- rnorm(n)
#' trt <- rbinom(n, 1, 0.5)
#' # discrete hazards per month: treatment lowers the event of interest and raises the competing event
#' tt <- st <- integer(n)
#' for (i in seq_len(n)) for (k in 0:23) {
#'   if (runif(1) < plogis(-3.2 + 0.5 * trt[i] + 0.4 * age[i])) { tt[i] <- k + 1L; st[i] <- 2L; break }
#'   if (runif(1) < plogis(-3.0 - 0.6 * trt[i] + 0.3 * age[i])) { tt[i] <- k + 1L; st[i] <- 1L; break }
#'   tt[i] <- 24L
#' }
#' d <- data.frame(time = tt, status = st, trt = trt, age = age)
#' se <- separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, randomized = TRUE,
#'                         method = "all", B = 0)
#' se
#' plot(se)
#' \donttest{
#' separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, times = c(12, 24), B = 200)
#' }
#' # sensitivity analysis of ipw_y: risk under (a_Y, a_D) = (1, 0) at month 24 over a range of t
#' # (t must keep every fitted monthly hazard within [0, 1]; the smallest here is about 0.007)
#' sapply(c(-0.005, 0, 0.005), function(t) {
#'   f <- separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, randomized = TRUE,
#'                          method = "ipw_y", sensitivity = t, B = 0, times = 24)
#'   f@estimates$risk[f@estimates$a_y == 1 & f@estimates$a_d == 0 & f@estimates$time == 24]
#' })
#' @export
separable_effects <- function(formula, data, treatment, breaks, times = NULL, cause = 1L,
                              method = c("gformula", "ipw_d", "ipw_y", "all"), randomized = FALSE, ps_formula = NULL,
                              time_terms = ~ poly(k, 3), censoring = NULL, weights = NULL, id = NULL, sensitivity = NULL,
                              B = 200L, level = 0.95, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  method <- match.arg(method)
  rng <- match.arg(rng)
  if (missing(formula) || !inherits(formula, "formula") || length(formula) != 3L)
    stop("formula must be Event(time, status) ~ covariates", call. = FALSE)
  if (missing(data) || !is.data.frame(data)) stop("data must be a data frame with one row per subject", call. = FALSE)
  if (missing(treatment) || !is.character(treatment) || length(treatment) != 1L || !treatment %in% names(data))
    stop("treatment: the name of a column of data, for example treatment = \"arm\"", call. = FALSE)
  if (missing(breaks) || is.null(breaks))
    stop("breaks: give the end points of the intervals of the discrete-time grid, starting at 0, for example breaks = 0:36 ",
         "for monthly intervals over three years (the estimates depend on the grid, so there is no default)", call. = FALSE)
  if (!is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks) || any(!is.finite(breaks)))
    stop("breaks must be at least two finite numbers", call. = FALSE)
  breaks <- as.double(breaks)
  if (is.unsorted(breaks, strictly = TRUE)) stop("breaks must be strictly increasing", call. = FALSE)
  if (breaks[1L] != 0) stop("breaks must start at 0 (the start of follow-up)", call. = FALSE)
  if (length(cause) != 1L || !is.numeric(cause) || is.na(cause) || cause < 1 || cause != round(cause))
    stop("cause must be a single whole number >= 1", call. = FALSE)
  cause <- as.integer(cause)
  if (!is.logical(randomized) || length(randomized) != 1L || is.na(randomized)) stop("randomized must be TRUE or FALSE", call. = FALSE)
  if (randomized && !is.null(ps_formula)) stop("ps_formula is the treatment model of randomized = FALSE; a randomised treatment needs none", call. = FALSE)
  if (!inherits(time_terms, "formula") || length(time_terms) != 2L) stop("time_terms must be a one-sided formula in k, for example ~ poly(k, 3)", call. = FALSE)
  if (!all(all.vars(time_terms) == "k")) stop("time_terms must be a formula in the interval index k only, for example ~ poly(k, 3) or ~ factor(k)", call. = FALSE)
  time_terms <- .sep_terms(time_terms, NULL, "time_terms")
  if (!is.null(censoring) && (!inherits(censoring, "formula") || length(censoring) != 2L))
    stop("censoring must be a one-sided formula, for example ~ age + sex", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  B <- suppressWarnings(as.integer(B))
  if (length(B) != 1L || is.na(B) || B < 0L) stop("B must be 0 or a number of bootstrap samples", call. = FALSE)
  if (B > 0L && B < 20L) stop("B: use at least 20 bootstrap samples (200 or more for intervals)", call. = FALSE)
  seed <- .resolve_seed(seed, rng, need = B > 0L)
  if (!is.null(weights) && (!is.numeric(weights) || length(weights) != nrow(data) || anyNA(weights) || any(!is.finite(weights)) || any(weights < 0)))
    stop("weights must be finite non-negative numbers, one per row of data", call. = FALSE)
  if (!is.null(weights) && !any(.sx_cmp("gt", weights, 0))) stop("weights: at least one weight must be above 0", call. = FALSE)
  if (!is.null(id) && (!is.character(id) || length(id) != 1L || !id %in% names(data)))
    stop("id: the name of the column of data that identifies the subjects, for example id = \"patient\"", call. = FALSE)

  if (!is.null(sensitivity)) {
    if (!is.function(sensitivity) && !(is.numeric(sensitivity) && length(sensitivity) == 1L && is.finite(sensitivity)))
      stop("sensitivity must be NULL, one finite number (the bias t on the probability scale) or a function(k, a_y, data) returning t ",
           "for every row of data", call. = FALSE)
    if (!method %in% c("ipw_y", "all"))
      stop("sensitivity applies to the weighted estimator with weights from the hazard of the event of interest (Stensrud et al. 2021, ",
           "sec. 7.3, eq. (26)): use method = \"ipw_y\" or \"all\"", call. = FALSE)
  }

  # ---- variables, complete cases, response
  tf <- .sep_terms(formula, data[setdiff(names(data), id)], "formula")
  formula <- stats::formula(tf)                                                  # with '.' written out
  rhs <- attr(tf, "term.labels")
  if ("k" %in% names(data) && "k" %in% all.vars(formula[[3L]]))
    stop("the name k is the interval index of the grid; rename the column 'k' of data", call. = FALSE)
  if (!is.null(censoring)) censoring <- stats::formula(.sep_terms(censoring, data[setdiff(names(data), c(id, all.vars(formula[[2L]])))], "censoring"))
  if (!is.null(ps_formula)) {
    if (!inherits(ps_formula, "formula") || length(ps_formula) != 3L || !identical(all.vars(ps_formula[[2L]]), treatment))
      stop("ps_formula must be a two-sided formula with the treatment on the left: treatment ~ covariates", call. = FALSE)
    ps_formula <- stats::formula(.sep_terms(ps_formula, data[setdiff(names(data), c(id, all.vars(formula[[2L]])))], "ps_formula"))
    if (treatment %in% all.vars(ps_formula[[3L]])) stop("ps_formula: the treatment cannot be a covariate of its own model", call. = FALSE)
    if ("k" %in% all.vars(ps_formula[[3L]]))
      stop("ps_formula: k is the interval index of the grid; the treatment model takes covariates at the start of follow-up only", call. = FALSE)
  }
  psf <- NULL
  vars <- unique(c(all.vars(formula), treatment, id, if (!is.null(censoring)) all.vars(censoring),
                   if (!is.null(ps_formula)) all.vars(ps_formula)))
  vars <- setdiff(vars, "k")
  miss <- setdiff(vars, names(data))
  if (length(miss)) stop("data does not have the variables: ", paste(miss, collapse = ", "), call. = FALSE)
  keep <- stats::complete.cases(data[, vars, drop = FALSE])
  if (!any(keep)) stop("no complete rows in data", call. = FALSE)
  d <- data[keep, , drop = FALSE]
  # text as factors with the values of all subjects: the grids hold one treatment value, or other rows than the fit
  for (v in setdiff(vars, id)) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
  w <- if (is.null(weights)) NULL else as.double(weights[keep])
  y <- eval(formula[[2L]], d, environment(formula))
  if (!inherits(y, "SurvXEvent")) stop("the left-hand side of the formula must be Event(time, status)", call. = FALSE)
  if (is.null(id)) .no_entry(y, "separable_effects() without id (one row per subject)")
  y <- unclass(y)
  cover <- NULL; tv <- character(0)
  if (is.null(id)) {
    time <- as.double(y[, 1L]); status <- as.integer(round(y[, 2L]))
    base <- d
  } else {
    # several rows per subject (counting-process form): grouped by subject in order of first appearance, order within a subject kept
    if (ncol(y) < 3L) stop("with id, the response is Event(stop, status, entry = start): one row per interval (start, stop] of a subject", call. = FALSE)
    code <- match(as.character(d[[id]]), unique(as.character(d[[id]])))
    o <- order(code); d <- d[o, , drop = FALSE]; y <- y[o, , drop = FALSE]; code <- code[o] - 1L
    if (!is.null(w)) w <- w[o]
    nsub <- max(code) + 1L
    first <- !duplicated(code); last <- !duplicated(code, fromLast = TRUE)
    st_row <- as.integer(round(y[, 2L]))
    if (any(st_row[!last] != 0L)) stop("with id, status must be 0 on every row of a subject except the last", call. = FALSE)
    cv <- .C("SX_sep_cover", nrow(d), code, as.double(y[, 3L]), as.double(y[, 1L]), as.integer(nsub), length(breaks), as.double(breaks),
             row = integer(nsub * (length(breaks) - 1L)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    if (cv$rc == -3L) stop("with id, the rows of each subject must be contiguous intervals (start, stop] in time order, the first starting at 0", call. = FALSE)
    .sx_rc(cv$rc, "rows of the subjects")
    cover <- cv$row
    time <- as.double(y[last, 1L]); status <- st_row[last]
    base <- d[first, , drop = FALSE]
    if (!identical(as.character(d[[treatment]]), as.character(base[[treatment]])[code + 1L]))
      stop("the treatment must be the same on every row of a subject (a baseline treatment)", call. = FALSE)
    if (!is.null(w)) {
      if (any(!.sx_cmp("eq", w, w[first][code + 1L]))) stop("weights must be the same on every row of a subject", call. = FALSE)
      w <- w[first]
    }
    # covariates that change within a subject
    for (v in setdiff(all.vars(formula[[3L]]), c("k", treatment))) {
      x <- d[[v]]; x0 <- base[[v]][code + 1L]
      if (if (is.numeric(x)) any(!.sx_cmp("eq", x, x0)) else !identical(as.character(x), as.character(x0))) tv <- c(tv, v)
    }
    if (length(tv) && method == "gformula")
      stop("with covariates that change over follow-up (", paste(tv, collapse = ", "), ") the g-formula needs models of the covariate ",
           "distribution (Stensrud et al. 2021, eq. (20)), which are not provided: use method = \"ipw_y\" or \"ipw_d\" (sec. 7.1)", call. = FALSE)
  }
  n <- length(time)
  if (!any(status == cause)) stop("cause ", cause, " does not occur in the data", call. = FALSE)
  if (!any(status > 0L & status != cause))
    stop("there is no competing event (status other than 0 and ", cause, "); separable effects need one: use adjusted_risk() for the total effect", call. = FALSE)

  # ---- treatment: exactly two values, the first is a = 0
  av <- base[[treatment]]
  lev <- if (is.factor(av)) levels(droplevels(av)) else as.character(sort(unique(av)))
  if (length(lev) != 2L)
    stop("the treatment must have exactly two values (it has ", length(lev), "); the separable effects of the sources are defined for a binary treatment", call. = FALSE)
  a <- match(as.character(av), lev) - 1L

  # ---- grid of intervals and person-interval rows (core)
  nk <- length(breaks) - 1L
  ex <- .sep_expand(time, status, cause, breaks)
  if (is.null(times)) times <- unique(breaks[-1L][as.integer(.sx_ew("pmax", .sx_ew("round", .sx_ew("mul", c(0.25, 0.5, 0.75, 1), nk)), 1))])
  # compared to 10 significant digits: 0.3 and the third of seq(0, 1, 0.1) differ in the last one
  at <- if (is.numeric(times)) match(.sx_ew("signif", as.double(times), 10), .sx_ew("signif", breaks[-1L], 10)) else NA
  if (!length(at) || anyNA(at)) stop("times must be end points of the intervals (values of breaks after the first)", call. = FALSE)
  times <- breaks[-1L][sort(unique(at))]

  # ---- designs: hazards of Y and D on time_terms + treatment + covariates; counterfactual grids with A set to 0 and 1
  hz <- stats::reformulate(c(attr(stats::terms(time_terms), "term.labels"), treatment, rhs))
  if (is.null(cover)) {
    rows <- d[ex$sub + 1L, , drop = FALSE]
    grid <- d[rep(seq_len(n), each = nk), , drop = FALSE]
  } else {                                              # the row of the subject in force at the start of each interval
    rows <- d[cover[ex$sub * nk + ex$k + 1L] + 1L, , drop = FALSE]
    grid <- d[cover + 1L, , drop = FALSE]
  }
  rows$k <- ex$k; grid$k <- rep(seq_len(nk) - 1L, n)
  # a treatment given as a factor or text enters the models as the 0/1 variable a: an interaction such as trt:k then has one column, not one for each
  # value, which together are collinear with time_terms
  given <- grid; tl <- lev
  if (!is.numeric(av)) {
    tl <- c("0", "1")
    rows[[treatment]] <- as.double(a[ex$sub + 1L]); grid[[treatment]] <- as.double(rep(a, each = nk))
  }
  mm <- .sep_design(hz, rows, grid, treatment, tl, "hazard models")
  pc <- 0L; mc <- NULL
  needc <- method != "gformula" && any(ex$c == 1L)
  if (needc) {
    cf <- if (is.null(censoring)) hz else
      stats::reformulate(c(attr(stats::terms(time_terms), "term.labels"), attr(stats::terms(censoring), "term.labels")))
    mc <- .sep_design(cf, rows, grid, treatment, tl, "censoring model")
    pc <- ncol(mc$X)
  }
  pa <- 0L; Xa <- NULL; ps <- NULL
  if (method != "gformula" && !randomized) {
    psf <- if (!is.null(ps_formula)) ps_formula else {
      lab <- rhs[!vapply(rhs, function(l) any(c(treatment, "k", tv) %in% all.vars(str2lang(l))), logical(1))]
      stats::reformulate(if (length(lab)) lab else "1", response = treatment)
    }
    Xa <- stats::model.matrix(stats::delete.response(stats::terms(psf)), stats::model.frame(stats::delete.response(stats::terms(psf)), base))
    .sx_check_collinear(Xa, "terms of the treatment model", skip = which(colnames(Xa) == "(Intercept)"))
    pa <- ncol(Xa)
    P <- .ar_mlogit(Xa, factor(lev[a + 1L], levels = lev), w)
    ps <- c(min = .sx_reduce("min", P[, 2L]), max = .sx_reduce("max", P[, 2L]))
  }
  code <- c(gformula = 1L, ipw_d = 2L, ipw_y = 3L, all = 0L)[[method]]
  one <- double(1)
  # ---- sensitivity function t_k(l_k, a_y) on the grid (one value per subject and interval, a_y = 0 block then a_y = 1)
  tsens <- NULL
  if (!is.null(sensitivity)) {
    tsens <- unlist(lapply(0:1, function(ay) {
      v <- if (is.function(sensitivity)) sensitivity(k = given$k, a_y = ay, data = given) else rep(as.double(sensitivity), nrow(grid))
      if (!is.numeric(v) || length(v) != nrow(grid) || anyNA(v) || any(!is.finite(v)))
        stop("sensitivity(k, a_y, data) must return ", nrow(grid), " finite numbers (one per row of data: subject and interval); a_y = ",
             ay, " gave ", if (is.numeric(v)) paste0(length(v), " values", if (anyNA(v) || any(!is.finite(v))) " with missing or infinite ones")
             else class(v)[1L], call. = FALSE)
      as.double(v)
    }))
  }
  inp <- list(ex = ex, n = n, nk = nk, a = a, py = ncol(mm$X), X = .rm(mm$X), X0 = .rm(mm$X0), X1 = .rm(mm$X1), pc = pc,
              C = if (pc) .rm(mc$X) else one, C0 = if (pc) .rm(mc$X0) else one, C1 = if (pc) .rm(mc$X1) else one,
              pa = pa, A = if (pa) .rm(Xa) else one, code = code, ts = tsens)
  fit <- .sep_call(inp, w)
  if (fit$rc != 0L) .sep_rc(fit$rc)
  ms <- if (method == "all") c("gformula", "ipw_d", "ipw_y") else method
  if (length(tv)) ms <- setdiff(ms, "gformula")         # time-varying covariates: weighted estimators only (sec. 7.1)

  # ---- bootstrap: subjects resampled; a subject drawn m times enters with frequency weight m (identical to repeating it)
  boot <- NULL; ok <- 0L
  if (B > 0L) {
    draws <- .sx_resample(n, B, seed)
    res <- list()
    for (s in split(seq_len(B), (seq_len(B) - 1L) %/% 25L)) {          # 25 samples in one call of the core; an interrupt is possible between the calls
      cnt <- vapply(s, function(b) tabulate(draws[b, ], n), integer(n))
      res <- c(res, .sep_boot(inp, w, cnt, fit))
    }
    ok <- length(res)
    if (ok < max(10L, B %/% 2L)) warning("only ", ok, " of ", B, " bootstrap samples could be fitted; no intervals", call. = FALSE)
    else boot <- res
  }
  tabs <- .sep_tables(fit$cif, boot, ms, breaks, times, level)

  # ---- diagnostics and warnings on checkable problems (ADR-023; design note Q5)
  atrisk <- tabulate(ex$k + 1L, nk)
  empty <- which(atrisk == 0L)
  if (length(empty))
    warning("no subject is followed in ", length(empty), " interval(s) of the grid (from ", format(breaks[min(empty)]),
            "); the estimates there extrapolate time_terms: end breaks at the last follow-up time", call. = FALSE)
  hit <- function(v) lev[!(0:1 %in% a[ex$sub[v == 1L] + 1L])]                # arms without an event of a kind
  for (z in list(list(hit(ex$y), "the event of interest"), list(hit(ex$d), "the competing event"))) if (length(z[[1L]]))
    warning("no subject with ", treatment, " = ", z[[1L]], " has ", z[[2L]], " within the grid: its hazard is estimated as 0 there, and the effects that rest on it ",
            "cannot be estimated from these data", call. = FALSE)
  if (!is.null(ps) && (.sx_cmp("lt", ps[["min"]], 0.025) || .sx_cmp("gt", ps[["max"]], 0.975)))
    warning("some predicted treatment probabilities are near 0 or 1 (", .num(ps[["min"]], 3L), " to ", .num(ps[["max"]], 3L),
            "): positivity is doubtful and the weighted estimators are unstable; compare with method = \"gformula\"", call. = FALSE)
  wm <- stats::setNames(fit$wmax, c("gformula", "ipw_d", "ipw_y"))[intersect(ms, c("ipw_d", "ipw_y"))]
  if (length(wm) && any(!is.finite(wm) | .sx_cmp("gt", wm, 50)))
    warning("the largest weight of a weighted estimator is ", .num(max(wm), 1L), " times the mean weight of its arm; ",
            "the estimate rests on few subjects (compare with method = \"gformula\")", call. = FALSE)
  coefs <- list(y = stats::setNames(fit$coef_y, colnames(mm$X)), d = stats::setNames(fit$coef_d, colnames(mm$X)),
                c = if (pc) stats::setNames(fit$coef_c, colnames(mc$X)) else NULL,
                a = if (pa) stats::setNames(fit$coef_a, colnames(Xa)) else NULL)
  ing <- .sx_cmp("le", time, breaks[nk + 1L])                 # event within the grid
  cnt <- c(subjects = n, event = sum(status == cause & ing), competing = sum(status > 0L & status != cause & ing),
           censored = sum(ex$c), rows = length(ex$k))
  SurvXSeparable(model_call = cl, settings = .sx_settings(), formula = formula, treatment = treatment, levels = lev, cause = cause, method = method,
                 randomized = randomized, breaks = breaks, times = times, estimates = tabs$estimates, effects = tabs$effects,
                 coefficients = coefs, diagnostics = list(wmax = wm, ps_range = ps, counts = cnt, empty = breaks[empty + 1L], time_varying = tv,
                 hazard_formula = hz, ps_formula = psf,
                 sensitivity = if (is.null(sensitivity)) NULL else if (is.function(sensitivity)) "function" else as.double(sensitivity)),
                 B = B, ok = ok, level = level, n = n)
}

# terms of one of the formulas; functions of the outcome models that have no meaning here are refused by name
.sep_terms <- function(f, data, what) {
  tt <- if (is.null(data)) stats::terms(f, specials = c("strata", "cluster", "frailty", "tt")) else
    stats::terms(f, specials = c("strata", "cluster", "frailty", "tt"), data = data)
  .sx_no_offset(tt)
  s <- names(Filter(Negate(is.null), attr(tt, "specials")))
  if (length(s))
    stop(s[1L], "() is not supported in ", what, " of separable_effects(): ",
         switch(s[1L], strata = "the pooled logistic models have no strata; enter the variable as a covariate, factor() for a number",
                cluster = "the intervals come from a bootstrap of the subjects", frailty = "the pooled logistic models have no random effect",
                tt = "for an effect that changes with time use an interaction with the interval index, for example trt:k"), call. = FALSE)
  tt
}

# person-interval rows of the core (sc_sep_expand)
.sep_expand <- function(time, status, cause, breaks) {
  n <- length(time); nb <- length(breaks)
  call <- function(cap) .C("SX_sep_expand", as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.integer(nb),
                           as.double(breaks), as.integer(cap), sub = integer(max(1L, cap)), k = integer(max(1L, cap)),
                           y = integer(max(1L, cap)), d = integer(max(1L, cap)), c = integer(max(1L, cap)), nrow = integer(1),
                           rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  r0 <- call(0L)
  if (r0$rc != 0L) stop("separable_effects(): times must be finite and not below 0, status a whole number >= 0", call. = FALSE)
  r <- call(r0$nrow)
  .sx_rc(r$rc, "person-interval rows")
  r[c("sub", "k", "y", "d", "c")]
}

# fitting rows X and counterfactual grid rows X0, X1 (treatment set to the first and second value) of a one-sided formula
.sep_design <- function(f, rows, grid, treatment, lev, what) {
  mf <- tryCatch(stats::model.frame(f, rows), error = function(e)
    stop("the ", what, " cannot be evaluated on the intervals with subjects at risk (", conditionMessage(e), "); a polynomial of degree 3 in time_terms needs at least ",
         "4 such intervals: use ~ poly(k, 2) or ~ factor(k), with two intervals ~ k and with one ~ 1", call. = FALSE))
  tr <- stats::terms(mf)
  X <- stats::model.matrix(tr, mf)
  .sx_check_collinear(X, paste("terms of the", what), skip = which(colnames(X) == "(Intercept)"))
  g <- function(l) {
    G <- tryCatch(stats::model.matrix(tr, stats::model.frame(tr, .ar_setarm(grid, treatment, l), xlev = stats::.getXlevels(tr, mf))), error = function(e)
      stop("the ", what, " cannot be evaluated on the grid of intervals (", conditionMessage(e), "); with time_terms = ~ factor(k) ",
           "every interval of breaks needs subjects at risk", call. = FALSE))
    if (!identical(colnames(G), colnames(X))) stop("the ", what, " cannot be evaluated on the grid", call. = FALSE)
    G
  }
  list(X = X, X0 = g(lev[1L]), X1 = g(lev[2L]))
}

# one call of the core (sc_sep_discrete); w: frequency weights per subject or NULL
.sep_call <- function(inp, w) {
  ex <- inp$ex; py <- inp$py; nk <- inp$nk; pc <- inp$pc; pa <- inp$pa
  r <- .C("SX_sep_discrete", length(ex$k), as.integer(inp$n), as.integer(nk), ex$sub, ex$k, ex$y, ex$d, ex$c, as.integer(inp$a),
          as.integer(py), inp$X, inp$X0, inp$X1, as.integer(py), inp$X, inp$X0, inp$X1,
          as.integer(pc), inp$C, inp$C0, inp$C1, as.integer(pa), inp$A, as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(inp$code), cif = double(if (inp$code == 0L) 12L * nk else 4L * nk), coef_y = double(py), coef_d = double(py),
          coef_c = double(max(1L, pc)), coef_a = double(max(1L, pa)), iterations = integer(3), wmax = double(3),
          as.integer(!is.null(inp$ts)), if (is.null(inp$ts)) double(1) else inp$ts, rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  r$cif[is.nan(r$cif)] <- NA_real_
  r
}

# the estimates of several bootstrap samples (sc_sep_boot), a list of those that could be fitted; cnt: how often each subject (row) was drawn in each
# sample (column); fit: the fit of the data, whose coefficients are the starting values
.sep_boot <- function(inp, w, cnt, fit) {
  ex <- inp$ex; py <- inp$py; nk <- inp$nk; pc <- inp$pc; pa <- inp$pa; nb <- ncol(cnt); size <- if (inp$code == 0L) 12L * nk else 4L * nk
  r <- .C("SX_sep_boot", length(ex$k), as.integer(inp$n), as.integer(nk), ex$sub, ex$k, ex$y, ex$d, ex$c, as.integer(inp$a),
          as.integer(py), inp$X, inp$X0, inp$X1, as.integer(py), inp$X, inp$X0, inp$X1,
          as.integer(pc), inp$C, inp$C0, inp$C1, as.integer(pa), inp$A, as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(inp$code), as.integer(!is.null(inp$ts)), if (is.null(inp$ts)) double(1) else inp$ts,
          fit$coef_y, fit$coef_d, fit$coef_c, fit$coef_a, as.integer(nb), cnt, cif = double(nb * size), rcs = integer(nb), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "separable_effects(): bootstrap")
  out <- lapply(seq_len(nb), function(b) r$cif[(b - 1L) * size + seq_len(size)])
  out[r$rcs == 0L & vapply(out, function(v) all(is.finite(v)), logical(1))]
}

.sep_rc <- function(rc) {
  stop(switch(as.character(rc),
    "-5" = "a hazard model has no event, or no subject without the event, among its rows (too few events of the cause or of the competing event in an arm)",
    "-6" = "a treatment arm has no subject",
    "-8" = paste("one arm has no event of interest within the grid: \"ipw_y\" weights the events of the arm a_D, so that it has no estimate; use method = \"ipw_d\" or",
                 "\"gformula\""),
    "-7" = paste("sensitivity: the hazard of the event of interest plus or minus t falls outside [0, 1] for some subjects and intervals;",
                 "t is a difference of two probabilities (Stensrud et al. 2021, sec. 7.3) and must keep the adjusted hazard a probability: use a smaller t"),
    "-3" = "the person-interval rows are inconsistent (internal error)",
    "-4" = "censored subjects need a censoring model (internal error)",
    "-2" = "the design of a model has a value that is not finite (check the covariates)",
    paste("internal error code", rc)), call. = FALSE)
}

.sep_combo <- c("00", "01", "10", "11")

# tables of the estimates at every end point of the grid and of the effects at `times`
.sep_tables <- function(cif, boot, ms, breaks, times, level) {
  nk <- length(breaks) - 1L; tk <- breaks[-1L]
  # cif: (4 x nk) per method in turn when method = "all", else one block
  block <- function(v, m) { i <- if (length(ms) > 1L) match(m, c("gformula", "ipw_d", "ipw_y")) - 1L else 0L
                            v[i * 4L * nk + seq_len(4L * nk)] }
  est <- list(); eff <- list()
  # effects: (label, contrast, first combination, second combination); difference = first - second
  ed <- list(c("total", "(1,1) vs (0,0)", "11", "00"),
             c("direct (a_D = 0)", "(1,0) vs (0,0)", "10", "00"), c("direct (a_D = 1)", "(1,1) vs (0,1)", "11", "01"),
             c("indirect (a_Y = 0)", "(0,1) vs (0,0)", "01", "00"), c("indirect (a_Y = 1)", "(1,1) vs (1,0)", "11", "10"))
  j <- match(times, tk)
  for (m in ms) {
    R <- matrix(block(cif, m), 4L, nk, byrow = TRUE)          # row 2 a_Y + a_D
    nb <- if (is.null(boot)) 0L else length(boot)
    arr <- if (nb) vapply(boot, function(v) matrix(block(v, m), 4L, nk, byrow = TRUE), matrix(0, 4L, nk)) else NULL   # 4 x nk x B
    for (q in 1:4) {
      sm <- if (nb) .sx_boot_summary(arr[q, , ], nb, nk, level)
            else list(sd = rep(NA_real_, nk), lower = rep(NA_real_, nk), upper = rep(NA_real_, nk))
      est[[length(est) + 1L]] <- data.frame(method = m, a_y = (q - 1L) %/% 2L, a_d = (q - 1L) %% 2L, time = tk, risk = R[q, ],
                                            se = sm$sd, lower = sm$lower, upper = sm$upper, stringsAsFactors = FALSE)
    }
    for (e in ed) {
      q1 <- match(e[3L], .sep_combo); q0 <- match(e[4L], .sep_combo)
      dd <- .sx_ew("sub", R[q1, j], R[q0, j]); rr <- .sx_ew("div", R[q1, j], R[q0, j])
      if (nb) {
        D <- .sx_ew("sub", arr[q1, j, ], arr[q0, j, ]); Q <- .sx_ew("logratio", arr[q1, j, ], arr[q0, j, ])
        s1 <- .sx_boot_summary(D, nb, length(j), level); s2 <- .sx_boot_summary(Q, nb, length(j), level, TRUE)
        se <- s1$sd; lo <- s1$lower; hi <- s1$upper; rlo <- .sx_ew("exp", s2$lower); rhi <- .sx_ew("exp", s2$upper)
      } else se <- lo <- hi <- rlo <- rhi <- rep(NA_real_, length(j))
      eff[[length(eff) + 1L]] <- data.frame(method = m, effect = e[1L], contrast = e[2L], time = times, difference = dd, se = se,
                                            lower = lo, upper = hi, ratio = rr, ratio_lower = rlo, ratio_upper = rhi,
                                            stringsAsFactors = FALSE)
    }
  }
  list(estimates = do.call(rbind, est), effects = do.call(rbind, eff))
}

# ----------------------------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------------------------
.sep_mname <- function(m) c(gformula = "parametric g-formula (Stensrud et al. 2020, eq. 10)",
                            ipw_d = "weighted, weights from the hazard of the competing event (eq. 11)",
                            ipw_y = "weighted, weights from the hazard of the event of interest (eq. 12)")[[m]]

.sep_lines <- function(x, detail = FALSE) {
  lv <- .pct(x@level); dg <- x@diagnostics; cn <- dg$counts
  hasci <- x@B > 0L && x@ok > 0L && any(is.finite(x@estimates$lower))
  out <- c(paste0("Separable effects of ", x@treatment, " on cause ", x@cause, " with a competing event (all other causes)"),
           paste0("  Treatment: ", x@treatment, " (a = 0: ", x@levels[1L], ", a = 1: ", x@levels[2L], ")   subjects: ", cn[["subjects"]],
                  "   events within the grid: ", cn[["event"]], " of interest, ", cn[["competing"]], " competing, ", cn[["censored"]], " censored"),
           paste0("  Grid: ", length(x@breaks) - 1L, " intervals from 0 to ", format(x@breaks[length(x@breaks)]),
                  "; hazards: pooled logistic on ", deparse1(dg$hazard_formula[[2L]])),
           if (any(x@method == c("ipw_d", "ipw_y", "all")))
             paste0("  Weighted estimators: ", if (x@randomized) "randomised treatment (no treatment model, as in the sources)"
                    else paste0("inverse probability of treatment weights, model ", deparse1(dg$ps_formula), " (extension, ADR-023)")),
           if (!is.null(dg$sensitivity))
             paste0("  Sensitivity analysis (Stensrud et al. 2021, sec. 7.3; ipw_y only): bias function t of dismissible condition (14) = ",
                    if (is.character(dg$sensitivity)) "user function" else format(dg$sensitivity),
                    "; the cross combinations use the hazard of arm a_Y plus (-1)^a_D t (corrected form of eq. (26), extension, ADR-024)"),
           if (hasci) paste0("  Intervals: percentile bootstrap, ", x@ok, " of ", x@B, " samples (models refitted in every sample)")
           else "  Intervals: none (B = 0); use B = 200 or more", "")
  for (m in unique(x@estimates$method)) {
    e <- x@estimates[x@estimates$method == m & x@estimates$time %in% x@times, , drop = FALSE]
    tab <- data.frame(time = format(e$time), `(a_Y, a_D)` = paste0("(", e$a_y, ", ", e$a_d, ")"), risk = .num(e$risk, 3L),
                      ci = if (hasci) .ci_text(e$lower, e$upper, 3L) else "-", check.names = FALSE)
    names(tab)[4L] <- paste0(lv, " CI")
    out <- c(out, paste0("Cumulative incidence of cause ", x@cause, ", ", .sep_mname(m)), .table_lines(tab), "")
    f <- x@effects[x@effects$method == m, , drop = FALSE]
    if (!detail) f <- f[f$effect %in% c("total", "direct (a_D = 0)", "indirect (a_Y = 1)"), , drop = FALSE]
    et <- data.frame(time = format(f$time), effect = f$effect, contrast = f$contrast, difference = .num(f$difference, 3L),
                     ci = if (hasci) .ci_text(f$lower, f$upper, 3L) else "-", ratio = .num(f$ratio, 2L),
                     rci = if (hasci) .ci_text(f$ratio_lower, f$ratio_upper) else "-", check.names = FALSE)
    names(et)[c(5L, 7L)] <- c(paste0(lv, " CI"), paste0(lv, " CI "))
    out <- c(out, "Effects (risk difference and risk ratio)", .table_lines(et), "")
  }
  tl <- max(x@times); m1 <- unique(x@estimates$method)[1L]
  g <- function(eff) x@effects[x@effects$method == m1 & x@effects$time == tl & x@effects$effect == eff, , drop = FALSE]
  tot <- g("total"); dir <- g("direct (a_D = 0)"); ind <- g("indirect (a_Y = 1)")
  pp <- function(v) paste0(if (v >= 0) "+" else "", .num(.sx_pct(v), 1L))
  out <- c(out, "Reading:",
           paste0("- At t = ", format(tl), " the total effect is ", pp(tot$difference), " percentage points = direct effect ",
                  pp(dir$difference), " (through the component acting on cause ", x@cause, ") + indirect effect ",
                  pp(ind$difference), " (through the component acting on the competing event)."),
           "- The indirect effect is the part of the effect that arises because the treatment changes the risk of the competing event.")
  ms_ <- unique(x@estimates$method)
  if (length(ms_) >= 2L) {
    a0 <- x@estimates[x@estimates$method == ms_[1L], ]
    dv <- unlist(lapply(ms_[-1L], function(mm) .sx_ew("sub", a0$risk, x@estimates$risk[x@estimates$method == mm])))
    dmax <- .sx_reduce("maxabs", dv, TRUE)
    out <- c(out, paste0("- The estimators differ by at most ", .num(.sx_pct(dmax), 1L), " percentage points: ",
                         if (.sx_cmp("lt", dmax, 0.02)) "they agree, so the conclusion does not hinge on one set of models."
                         else "they rest on different models (hazard of the event of interest, of the competing event, censoring, treatment): check them."))
  }
  if (length(dg$wmax) || !is.null(dg$ps_range)) {
    out <- c(out, "", "Weights:",
             if (length(dg$wmax)) paste0("  largest weight relative to the mean weight of its arm: ",
                                         paste(names(dg$wmax), .num(dg$wmax, 1L), sep = " ", collapse = ", ")),
             if (!is.null(dg$ps_range)) paste0("  predicted Pr(", x@treatment, " = ", x@levels[2L], " | L): ", .num(dg$ps_range[["min"]], 3L),
                                               " to ", .num(dg$ps_range[["max"]], 3L)))
  }
  if (detail) {
    co <- x@coefficients
    cl <- function(v, lab) if (!is.null(v)) c(paste0("  ", lab), .table_lines(data.frame(term = names(v), coefficient = .num(v, 4L)), 4L))
    out <- c(out, "", "Fitted models (pooled logistic; treatment model logistic):",
             cl(co$y, paste0("hazard of cause ", x@cause)), cl(co$d, "hazard of the competing event"), cl(co$c, "censoring hazard"),
             cl(co$a, "treatment model"))
  }
  out <- c(out, "", "Assumptions (Stensrud et al. 2020, sec. 5):",
           "- Dismissible component conditions: one component of the treatment acts on the event of interest only, the other on the competing event only (not testable in a two-arm study).",
           "- The two components exist at least as hypothetical treatments that could be given in the four combinations.",
           "- The covariates contain the common causes of treatment and the events and of the two events; positivity.",
           "- Correct pooled logistic models (hazards; for the weighted estimators also censoring and, unless randomised, treatment).",
           if (length(dg$time_varying)) paste0("- Time-varying covariates (", paste(dg$time_varying, collapse = ", "), "): ",
             "ipw_d assumes that the component acting on the competing event does not affect them, ipw_y that the component acting on the ",
             "event of interest does not affect them (Stensrud et al. 2021, sec. 7.1)."),
           if (length(dg$empty)) paste0("- No subject is followed in the interval(s) ending at ", paste(format(dg$empty), collapse = ", "),
                                        ": the estimates there extrapolate the time function."))
  c(out, "", .method_lines(.method_keys(x)))
}

S7::method(print, SurvXSeparable) <- function(x, ...) { cat(.sep_lines(x, FALSE), sep = "\n"); invisible(x) }
S7::method(summary, SurvXSeparable) <- function(object, ...) { cat(.sep_lines(object, TRUE), sep = "\n"); invisible(object) }

S7::method(as.data.frame, SurvXSeparable) <- function(x, row.names = NULL, optional = FALSE, what = c("risk", "effect", "curve"), ...) {
  what <- match.arg(what)
  switch(what, risk = x@estimates[x@estimates$time %in% x@times, , drop = FALSE], effect = x@effects, curve = x@estimates)
}

# the methods of a figure: one or several of those of the result
.sx_shown <- function(method, have) {
  if (is.null(method)) return(have)
  if (!is.character(method) || !length(method) || !all(method %in% have))
    stop("method must be one or several of the methods of the result: ", paste0("\"", have, "\"", collapse = ", "), call. = FALSE)
  unique(method)
}

.sep_curve <- function(x, method) {
  cv <- x@estimates[x@estimates$method == method, , drop = FALSE]
  do.call(rbind, lapply(split(cv, paste(cv$a_y, cv$a_d)), function(z)
    data.frame(time = c(0, z$time), risk = c(0, z$risk), lower = c(0, z$lower), upper = c(0, z$upper), combination = paste0("(a_Y, a_D) = (", z$a_y[1L], ", ", z$a_d[1L], ")"))))
}

S7::method(plot, SurvXSeparable) <- function(x, method = NULL, col = NULL, lty = NULL, lwd = 2, interval = TRUE, legend = TRUE,
                                             title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  ms <- .sx_shown(method, unique(x@estimates$method))
  bands <- interval && any(is.finite(x@estimates$lower))
  col <- rep_len(col %||% c("#0072B2", "#56B4E9", "#E69F00", "#D55E00"), 4L); lty <- .sx_lty(4L, lty)
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Cumulative incidence of cause ", x@cause, " under the four treatment combinations (separable effects)",
                                                      if (bands) ", pointwise intervals"),
                          xlab = "Time", ylab = paste0("Cumulative incidence, cause ", x@cause)), title, subtitle, xlab, ylab, caption)
  leg <- if (isTRUE(legend)) c(unique(.sep_curve(x, ms[1L])$combination)) else NULL
  op <- graphics::par(mfrow = c(1L, length(ms)), mar = c(4, 4.2, 2.6, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb, leg)
  shown <- x@estimates[x@estimates$method %in% ms, , drop = FALSE]
  yl <- c(0, max(c(shown$risk, if (bands) shown$upper), na.rm = TRUE))              # one scale, so that the methods can be compared
  for (m in ms) {
    cv <- .sep_curve(x, m); cb <- unique(cv$combination)
    .sx_canvas(list(...), NA, xlim = c(0, max(cv$time)), ylim = yl, xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (is.null(lb$ylab)) "" else lb$ylab)
    if (bands) for (i in seq_along(cb)) {
      z <- cv[cv$combination == cb[i], ]; ux <- .sx_stair_x(z$time)
      graphics::polygon(c(ux, rev(ux)), c(.sx_stair_y(z$lower), rev(.sx_stair_y(z$upper))), col = grDevices::adjustcolor(col[i], 0.12), border = NA)
    }
    for (i in seq_along(cb)) { z <- cv[cv$combination == cb[i], ]; graphics::lines(z$time, z$risk, type = "s", lwd = lwd, col = col[i], lty = lty[i]) }
    graphics::title(c(gformula = "g-formula", ipw_d = "weighted (hazard of the competing event)", ipw_y = "weighted (hazard of cause)")[[m]], cex.main = 0.9, font.main = 1)
  }
  .sx_outer_close(lb, leg, 0.8, col = col[seq_along(leg)], lwd = lwd, lty = lty[seq_along(leg)])
  invisible(x)
}

S7::method(autoplot, SurvXSeparable) <- function(object, ...) .separable_autoplot(object, ...)

# HTML report: the printed summary, the figure, the tables of risks and effects, the methods with their sources,
# the assumptions, the call and the references (layout as the report of adjusted_risk(); no computation)
S7::method(report, SurvXSeparable) <- function(x, file = NULL, width = 9, height = 4.5, ...) {
  .sx_check_args()
  file <- .rp_file(file, width, height)
  esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
  tf <- tempfile(fileext = ".png")
  grDevices::png(tf, width = width, height = height, units = "in", res = 110)
  ok <- tryCatch({ plot(x); TRUE }, error = function(e) FALSE)
  grDevices::dev.off()
  img <- if (ok && file.exists(tf)) paste0("<img alt='cumulative incidence under the four combinations' src='data:image/png;base64,",
                                           .b64(readBin(tf, "raw", file.info(tf)$size)), "'/>") else ""
  unlink(tf)
  dg <- x@diagnostics; ms <- unique(x@estimates$method)
  e <- as.data.frame(x, what = "risk")
  rt <- data.frame(method = e$method, time = format(e$time), `(a_Y, a_D)` = paste0("(", e$a_y, ", ", e$a_d, ")"),
                   risk = .num(e$risk, 3L), se = .num(e$se, 3L), lower = .num(e$lower, 3L), upper = .num(e$upper, 3L), check.names = FALSE)
  f <- x@effects
  et <- data.frame(method = f$method, time = format(f$time), effect = f$effect, contrast = f$contrast,
                   difference = .num(f$difference, 3L), se = .num(f$se, 3L), lower = .num(f$lower, 3L), upper = .num(f$upper, 3L),
                   ratio = .num(f$ratio, 3L), `ratio lower` = .num(f$ratio_lower, 3L), `ratio upper` = .num(f$ratio_upper, 3L),
                   check.names = FALSE)
  methods <- paste0("<p>",
    "Separable effects (Stensrud et al. 2020; Stensrud et al. 2021) split the effect of ", esc(x@treatment),
    " on the cumulative incidence of cause ", x@cause, " into a direct part, through a component A<sub>Y</sub> acting on the event of interest, ",
    "and an indirect part, through a component A<sub>D</sub> acting on the competing event. Time was divided into ", length(x@breaks) - 1L,
    " intervals; discrete hazards were fitted by pooled logistic regression (", esc(deparse1(dg$hazard_formula[[2L]])), "). ",
    if ("gformula" %in% ms) "The parametric g-formula (Stensrud et al. 2020, eq. 10) combined the hazard of the event of interest under a<sub>Y</sub> with that of the competing event under a<sub>D</sub>, averaged over the covariates. " else "",
    if (any(c("ipw_d", "ipw_y") %in% ms)) paste0("The weighted estimators (Stensrud et al. 2020, eqs. 11 and 12) reweighted one arm by the ratio of the hazards of ",
      "the competing event or of the event of interest and by inverse probability of censoring weights",
      if (x@randomized) "; the treatment was taken as randomised, as in the sources. "
      else paste0("; inverse probability of treatment weights (Robins, Hernan and Brumback 2000) from the model ", esc(deparse1(dg$ps_formula)), " were added (extension, ADR-023). ")) else "",
    if (length(dg$time_varying)) paste0("Time-varying covariates (", esc(paste(dg$time_varying, collapse = ", ")),
      ") entered the hazards with the value in force at the start of each interval (Stensrud et al. 2021, sec. 7.1). ") else "",
    if (!is.null(dg$sensitivity)) paste0("A sensitivity analysis of the dismissible condition (Stensrud et al. 2021, sec. 7.3) used the bias function t = ",
      esc(if (is.character(dg$sensitivity)) "a user function" else format(dg$sensitivity)),
      " in the corrected form of eq. (26) (extension, ADR-024). ") else "",
    if (x@B > 0L && x@ok > 0L) paste0("Percentile intervals come from ", x@ok, " of ", x@B,
      " bootstrap samples in which every model was refitted (Efron and Tibshirani 1993).") else "No bootstrap was run (B = 0), so no intervals are given.",
    "</p>")
  assum <- c("Dismissible component conditions: A<sub>Y</sub> acts on the event of interest only and A<sub>D</sub> on the competing event only (not testable in a two-arm study).",
             "The two components exist at least as hypothetical treatments that could be given in the four combinations.",
             "The covariates contain the common causes of treatment and the events and of the two events; positivity.",
             "Correct pooled logistic models (hazards; for the weighted estimators also censoring and, unless randomised, treatment).",
             if (length(dg$time_varying)) "With time-varying covariates: ipw_d assumes that A<sub>D</sub> does not affect them, ipw_y that A<sub>Y</sub> does not (Stensrud et al. 2021, sec. 7.1).")
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX separable effects</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}",
            "table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right}",
            "th:first-child,td:first-child{text-align:left}pre{background:#f6f6f6;padding:1em;overflow-x:auto}img{max-width:100%}",
            ".note{background:#fff8e1;padding:.6em 1em;border-left:4px solid #f0b400}</style></head><body>",
            "<h1>Separable direct and indirect effects</h1>", paste0("<p>SurvX ", as.character(utils::packageVersion("SurvX")), ", ", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>"),
            "<h2>Summary</h2>", paste0("<pre>", esc(paste(.sep_lines(x, FALSE), collapse = "\n")), "</pre>"),
            "<h2>Figure</h2>", img,
            "<h2>Cumulative incidence under the four combinations</h2>", .html_table(rt),
            "<h2>Effects</h2>", .html_table(et),
            "<h2>Methods</h2>", methods,
            "<div class='note'><p><b>Assumptions</b></p><ul>", paste0("<li>", assum, "</li>"), "</ul></div>",
            "<h2>Code</h2>", paste0("<pre>", esc(paste(deparse(x@model_call), collapse = "\n")), "</pre>"),
            "<h2>References</h2>", paste0("<p>", esc(.scan_refs(.method_keys(x))), "</p>"), "</body></html>")
  writeLines(html, file, useBytes = TRUE)
  .rp_done(file)
}
