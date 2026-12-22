# Evaluation of predicted risks from any source: risk_input() validates and labels external predictions, assess() chooses and
# computes the measures (Brier score, time-dependent AUC, calibration, decision curve, concordance) with the primitives of the
# package. The measures themselves are computed in the core (survcore/assess.hpp); nothing is recomputed here.

#' Predicted risks from any source
#'
#' @description
#' Wraps predicted risks produced outside the package (another R package, a machine-learning model, Python) so that
#' \code{\link{assess}} can evaluate them with the same measures as the models of the package. The constructor only
#' validates and labels the predictions; it computes nothing.
#'
#' \strong{Use it when} the predictions come from a model that SurvX did not fit. \strong{Not needed} for the models of
#' the package, which \code{assess()} takes directly.
#' @param risk predicted probabilities that the event of interest (the cause \code{cause}) has occurred by the times:
#'   a vector (one time) or a matrix or data frame with one row per subject and one column per time. For competing risks
#'   give the cumulative incidence of the cause, not one minus the survival.
#' @param times the times (horizons) of the columns of \code{risk}: positive, increasing, one per column.
#' @param cause the cause (competing risks) or 1 (one event type) the risks refer to.
#' @param label a name for the source, used in tables and plots.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXRisk} with the slots \code{risk} (matrix), \code{times}, \code{cause},
#'   \code{label} and \code{n}; \code{print()}, \code{summary()}, \code{as.data.frame()} and \code{plot()} (histograms).
#' @references Gerds TA, Kattan MW (2021) Medical Risk Prediction Models: With Ties to Machine Learning. Chapman and
#'   Hall/CRC. All references: \code{sx_references("risk_input")}.
#' @seealso \code{\link{assess}}
#' @examples
#' set.seed(1)
#' p <- runif(100, 0, 0.5)
#' r <- risk_input(p, times = 2, label = "my model")
#' r
#' @aliases SurvXRisk
#' @export
risk_input <- function(risk, times, cause = 1L, label = NULL) {
  .sx_check_args()
  if (is.data.frame(risk)) risk <- as.matrix(risk)
  if (!is.numeric(risk)) stop("risk must be numeric: a vector (one time) or a matrix with one column per time", call. = FALSE)
  if (is.null(dim(risk))) risk <- matrix(as.double(risk), ncol = 1L)
  if (length(dim(risk)) != 2L) stop("risk must be a vector or a matrix (subjects in rows, times in columns)", call. = FALSE)
  if (missing(times) || !is.numeric(times) || !length(times)) stop("times: give the time (horizon) of every column of risk", call. = FALSE)
  times <- as.double(times)
  if (length(times) != ncol(risk)) stop("times has ", length(times), " values but risk has ", ncol(risk), " columns", call. = FALSE)
  if (any(!is.finite(times)) || .sx_reduce("min", times) <= 0) stop("times must be positive and finite", call. = FALSE)
  if (length(times) > 1L && .sx_reduce("min", .sx_ew("sub", times[-1L], times[-length(times)])) <= 0)
    stop("times must be strictly increasing", call. = FALSE)
  if (any(!is.finite(risk))) stop("risk has missing or non-finite values: remove or impute them first", call. = FALSE)
  if (nrow(risk) < 2L) stop("risk needs at least two subjects", call. = FALSE)
  if (.sx_reduce("min", as.double(risk)) < 0 || .sx_reduce("max", as.double(risk)) > 1)
    stop("risk must be probabilities in [0, 1] (for a competing-risks cause: its cumulative incidence by each time)", call. = FALSE)
  if (!is.numeric(cause) || length(cause) != 1L || is.na(cause) || cause < 1 || cause != round(cause)) stop("cause must be a whole number >= 1", call. = FALSE)
  label <- if (is.null(label)) "risk" else as.character(label)
  if (length(label) != 1L || !nzchar(label)) stop("label must be one non-empty string", call. = FALSE)
  rk <- unname(matrix(as.double(risk), nrow(risk), ncol(risk)))
  SurvXRisk(risk = rk, times = times, cause = as.integer(cause), label = label, n = nrow(rk))
}

S7::method(print, SurvXRisk) <- function(x, ...) {
  cat("Predicted risks of cause ", x@cause, " (", x@label, "): ", x@n, " subjects, ", length(x@times), " time",
      if (length(x@times) > 1L) "s", " (", paste(format(x@times), collapse = ", "), ")\n", sep = "")
  q <- do.call(rbind, lapply(seq_along(x@times), function(j) .sx_quantile_set(x@risk[, j])))
  cat(.table_lines(data.frame(time = format(x@times), min = .num(q[, 1L], 3L), median = .num(q[, 2L], 3L), mean = .num(q[, 3L], 3L),
                              max = .num(q[, 4L], 3L), check.names = FALSE)), sep = "\n")
  cat("Use assess() to evaluate them against the observed outcome.\n")
  invisible(x)
}
S7::method(summary, SurvXRisk) <- function(object, ...) { print(object); invisible(object) }
S7::method(as.data.frame, SurvXRisk) <- function(x, row.names = NULL, optional = FALSE, ...) {
  d <- as.data.frame(x@risk); names(d) <- paste0("t=", format(x@times, trim = TRUE)); d
}
S7::method(plot, SurvXRisk) <- function(x, col = "#0072B2", title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                        caption = .sx_auto, ...) {
  .sx_check_args()
  nt <- length(x@times)
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Distribution of the predicted risks of ", x@label), xlab = "predicted risk", ylab = "Frequency"),
                     title, subtitle, xlab, ylab, caption)
  op <- graphics::par(mfrow = c(1L, min(nt, 4L)), mar = c(4, 4, 2.4, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb)
  for (j in seq_len(min(nt, 4L))) graphics::hist(x@risk[, j], main = paste0("t = ", format(x@times[j])), font.main = 1, col = col,
                                                 xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab, ...)
  .sx_outer_close(lb)
  invisible(x)
}

# min, median, mean, max of a numeric vector (core)
.sx_quantile_set <- function(v) c(.sx_reduce("min", v), .sx_quantile(v, 0.5), .sx_reduce("mean", v), .sx_reduce("max", v))

#' Evaluate predicted risks
#'
#' @description
#' One entry point for the evaluation of predicted risks of an event, or of the cumulative incidence of a cause with
#' competing risks, by chosen times: the Brier score with the index of prediction accuracy, the time-dependent AUC,
#' calibration (observed against predicted risk in groups, the observed/expected ratio and the integrated calibration
#' index), net benefit for decisions and the concordance index. The sources can be models fitted by this package or
#' predictions from anywhere (\code{\link{risk_input}}), one or several; with several, the differences from the best
#' source are tested. With \code{measures = "auto"} the function chooses the measures that suit the data and the input
#' and says which it skipped and why.
#'
#' \strong{Use it when} the report asks how well risk predictions work at the horizons that matter: for one event type or
#' one cause with competing risks, under right censoring, for models of this package, of other packages, or for risks given
#' as numbers. Delayed entry of the evaluation data is not taken into account.
#'
#' \strong{Use something else when} competing models are to be fitted and cross-validated in one step
#' (\code{\link{compare_models}}, \code{\link{model_scan}}), a single number is needed (\code{\link{brier_score}},
#' \code{\link{auc_t}}, \code{\link{cindex}}), or ROC curves of a marker are the subject (\code{\link{roc_curve}}).
#' @param x a fitted model of the package, a \code{\link{risk_input}} object, or a (named) list of them.
#' @param time,status follow-up time and status (0 = censored, 1..K = cause) as vectors, or the names of columns of
#'   \code{data}. May be omitted when \code{x} contains a fitted model (taken from its formula and \code{data}).
#' @param data the data frame the models predict for (the evaluation sample). For a fitted model without \code{data}
#'   the data of the fit are used (an apparent evaluation, optimistic).
#' @param times the horizons. Default: the times of the \code{risk_input} objects (common ones), otherwise the quartiles
#'   of the event times of the cause.
#' @param cause the cause of interest (for \code{risk_input} sources the cause they carry).
#' @param measures \code{"auto"} (default) or any of \code{"brier"}, \code{"ibs"} (integrated Brier score, needs two or more
#'   \code{times}), \code{"auc"}, \code{"calibration"}, \code{"slope"},
#'   \code{"decision"}, \code{"roc"}, \code{"cindex"}, \code{"d"}, \code{"threshold"}: give one or several to compute only those (for example
#'   \code{measures = "brier"}); the default chooses the measures that suit the data and reports those it skipped.
#'   Only the measures asked for are printed. The per-time table holds the Brier score, the AUC, calibration and the slope;
#'   \code{as.data.frame(x, what = )} gives the other blocks, and when only such measures were asked for,
#'   \code{as.data.frame(x)} returns the first of them. \code{plot(x)} draws the first figure these measures allow (the
#'   distribution of the predicted risks when there is no other).
#' @param groups number of risk groups of the calibration table.
#' @param cutoffs risk values in \eqn{[0, 1]} for \code{measures = "threshold"} (required there, refused otherwise): at each time and cutoff the sensitivity, specificity,
#'   positive and negative predictive value of calling a subject positive when the predicted risk is at least the cutoff, with percentile bootstrap intervals
#'   (\code{B} replicates, \code{seed}/\code{rng}, whole clusters when \code{cluster} is given). The values are those of the cumulative/dynamic ROC curve of
#'   \code{\link{roc_curve}} (Heagerty et al. 2000; Blanche et al. 2013 with competing risks); the predictive values use the prevalence of the sample.
#'   No published study validates the coverage of the interval for these values, and a note says so.
#' @param by the measure that names the reference model of the differences between sources: \code{"brier"}, \code{"auc"} or
#'   \code{"ibs"}, one of the computed \code{measures}; \code{NULL} (default): the first of the Brier score, the integrated
#'   Brier score and the AUC that is computed. The reference is chosen at every time (\code{"ibs"}: once, over all times).
#' @param level confidence level.
#' @param thresholds risk thresholds of the decision curve.
#' @param censoring how the inverse probability of censoring weights of the Brier score and the AUC are made.
#'   \code{NULL} or \code{"km"} (default): the Kaplan-Meier estimate of the censoring distribution, valid when censoring does
#'   not depend on covariates. A one-sided formula such as \code{~ age + sex} (or \code{~ age + strata(centre)}): a Cox model
#'   for the censoring time on those columns of \code{data} (Gerds and Schumacher 2006), for censoring that depends on covariates;
#'   \code{~ strata(centre)} alone gives the Kaplan-Meier estimate within strata. Or the weights themselves, from your own
#'   censoring model: a matrix with one row per subject and one column per time (\code{1/G(T_i-)} for a subject with an event
#'   by the time, \code{1/G(t)} for one still at risk after it, 0 for one censored before it), or a
#'   \code{function(data, times, time, status)} returning such a matrix.
#' @param check_censoring \code{TRUE} (default): with the Kaplan-Meier weights and \code{data}, test whether censoring depends on
#'   the columns of \code{data} and warn when it does.
#' @param predict how to get the predicted risks of a source that is not a model of this package and not a
#'   \code{risk_input} object: a \code{function(object, newdata, times, cause)} that returns a matrix with one row per
#'   subject (in the order of \code{data}) and one column per time, the probability that the event (competing risks: the
#'   cumulative incidence of the cause) has occurred by that time; it may name fewer arguments. One function for all sources
#'   or a list named like the sources. Without it, models of other packages are asked through
#'   \code{riskRegression::predictRisk()}, which knows \code{coxph}, \code{cph}, \code{CauseSpecificCox}, \code{FGR},
#'   \code{rfsrc}, \code{ranger}, \code{glm} and more.
#' @param score the risk score of the concordance index when it cannot be found: a numeric vector (one per subject, larger =
#'   higher risk) or a \code{function(object, newdata)}, one for all sources or a list named like the sources. Found
#'   automatically for \code{cox()}, \code{fg()} and \code{csc()} fits of this package and \code{coxph}/\code{cph} objects (the
#'   linear predictor).
#' @param landmark \code{NULL} (default) or one time \eqn{s}: evaluate the risk in the window after \eqn{s} of the subjects still
#'   event-free and under observation at \eqn{s}: those with time above \eqn{s} and, with delayed entry, entry at or before
#'   \eqn{s}. The time is counted from \eqn{s} and \code{times} are times since \eqn{s}. See the section on evaluation from a
#'   later time.
#' @section Evaluation from a later time (\code{landmark = }) and delayed entry:
#' With delayed entry (\code{Event(time, status, entry = )}) subjects are not observed from time 0, so measures from time 0
#' cannot be computed and \code{assess()} stops; give \code{landmark = s}. The measures then describe the prediction, made at
#' \eqn{s} for a subject event-free at \eqn{s}, of the event in the following time.
#' \itemize{
#'   \item A model of SurvX fitted to the whole follow-up gives \eqn{(F(s+t) - F(s))/(1 - F(s))}; with competing events
#'     \eqn{(F_c(s+t) - F_c(s))/(1 - \sum_k F_k(s))}, which needs every cause: \code{csc()}, a joint or constrained
#'     \code{directcif()} or a competing-risks \code{rforest()}. \code{fg_path()} and weighted \code{directcif()} model one
#'     cause and are refused there; \code{cifreg_binom()} and \code{pseudo_glm()} are refused.
#'   \item \code{fg()} also models one cause. For it the other causes are fitted by \code{fg()} with the same formula on the
#'     data of the model, and the incidences of all causes are made coherent (\code{\link{cif_coherent}}); a note says so.
#'     This is an extension. \strong{What is scored is then this set of Fine-Gray models, not the model of the one cause
#'     alone}, and the models of the other causes can be wrong where the given one is right: proportional subdistribution
#'     hazards cannot hold exactly for every cause. In a simulation (\code{validation/landmark_entry/mc_fg.R}) in which the
#'     model of cause 1 was true, its risk from time 0 had an error of at most 0.003 and the risk after time \eqn{s} of up
#'     to 0.02 at extreme covariate values; where no cause followed a Fine-Gray model, the errors were 0.09 from time 0 and
#'     0.19 after \eqn{s} (\code{csc()}: 0.01). The stored call must give the model back on the data of the fit.
#'   \item Landmark supermodels (\code{landmark(..., model = )}) give the risk in their own window and need \code{time} and
#'     \code{status}. A \code{predict =} function must give the risk in the window. \code{risk_input()} objects carry no entry
#'     times: with delayed entry give the data of the subjects who entered by \eqn{s} only.
#'   \item \code{time} and \code{status} may be left out when a model names them in \code{Event()}; \code{data} holds the
#'     covariate values at \eqn{s}. Entry times are taken from the \code{Event()} of the first model that names them.
#'   \item Assumptions: entry is independent of the event time given survival to entry (independent left truncation); where
#'     entry depends on covariates, the subjects at \eqn{s} have another covariate mix than the population, and the measures
#'     describe these subjects. Censoring as elsewhere.
#'   \item Source: the evaluation of subjects at risk at \eqn{s} is that of van Houwelingen (2007), sec. 2, who excludes
#'     left truncation there; its use with delayed entry is an extension, checked by simulation with a known truth
#'     (\code{validation/landmark_entry}: bias of the Brier score and of the AUC within the Monte Carlo error, coverage of the
#'     95\% intervals 0.94 to 0.96).
#'   \item \code{validation = "cv"} or \code{"bootstrap"} is not available with \code{landmark}; use
#'     \code{\link{compare_models}(landmark = )} for cross-validation.
#' }
#' @param cindex_method \code{"harrell"} (default) or \code{"uno"}: Harrell's concordance index, or Uno's censoring-weighted
#'   version (Uno et al. 2011), which does not depend on the censoring distribution of the sample.
#' @param cindex_tied_censoring \code{"control"} (default) or \code{"exclude"}: whether a subject censored at the time of a case is
#'   compared with it in the concordance index (argument \code{tied_censoring} of \code{\link{cindex}}).
#' @param tau for the concordance index, only pairs whose first time is at most \code{tau} are used (default \code{Inf}: all);
#'   a finite \code{tau} is recommended with \code{cindex_method = "uno"} when the late follow-up is thin.
#' @param fit for validation by refitting: a function \code{function(data)} that fits the model to a training set and returns a model that
#'   \code{assess()} accepts (a model of this package, or of another package with \code{predict =}), or a list of such functions named like the
#'   sources. Used only with \code{validation}. \code{NULL} (default): a fitted model of this package is refitted from its stored
#'   call. The call is first evaluated on \code{data} and is used only when it gives back the predictions of the model; otherwise
#'   (data that are not those of the fit, objects of the call that are not available, a random method without a seed, an argument
#'   with one value per row such as a vector of weights) the validation stops and asks for \code{fit}. A selection of covariates made
#'   before the model was fitted is not repeated; to validate it, give \code{fit} with the selection inside.
#' @param validation \code{"none"} (default), \code{"cv"} (K-fold cross-validation with pooled out-of-fold risks) or \code{"bootstrap"}
#'   (optimism-corrected bootstrap). Both refit the model with \code{fit} and report, apparent and validated, those of the Brier
#'   score (with IPA), the AUC, O/E and ICI (\code{"calibration"}), the calibration slope, D and \eqn{R^2_D}, the concordance index
#'   and the sensitivity, specificity and predictive values at \code{cutoffs} that \code{measures} asks for (the last in
#'   \code{as.data.frame(x, what = "validation_threshold")}). The validated value is the one of the pooled out-of-fold risks, or the
#'   apparent value minus the mean bootstrap optimism (Efron 1983; Harrell et al. 1996; the .632+ correction is not used, as it is
#'   defined for a prediction-error loss, not for an index of discrimination). D and the concordance index use the linear predictor of
#'   each refitted model; the bootstrap does not use clusters in these statistics. No published study validates the correction for
#'   these measures with censored data, and a note says so. A request for none of these stops.
#' @param folds,B number of folds of the cross-validation, number of bootstrap replicates. The folds are stratified by the event
#'   status, as in \code{\link{compare_models}}; with \code{cluster} they keep whole clusters.
#' @param seed,rng seed of the folds and of the bootstrap, and the generator (\code{"R"}: set by \code{set.seed()} when \code{seed} is
#'   \code{NULL}; \code{"core"}: needs a whole-number seed).
#' @param cluster \code{NULL}, a column of \code{data} or a vector: subjects of one cluster are dependent. Standard errors, intervals and p-values then use influence functions summed within clusters (Liang and Zeger 1986; Lin and Wei 1989); in the validation by refitting whole clusters are kept together in the folds and resampled in the bootstrap.
#' @param se how the standard errors of the Brier score, the AUC, the integrated Brier score and their differences treat the censoring weights: \code{"estimated"} (the default) includes the estimation of the censoring distribution in the influence function (Blanche et al. 2013; equal to \code{riskRegression::Score(conservative = FALSE)}); \code{"conservative"} takes the weights as known, which gives larger values (\code{riskRegression::Score(conservative = TRUE)}). The same holds for a Kaplan-Meier model within strata and for a Cox model of the censoring time (\code{censoring = ~ strata(g)} or \code{~ x1 + x2}); weights supplied by the user (a matrix or function) are taken as known. With \code{weights} or \code{cluster} the estimated form is an extension (checked against repeated rows and a bootstrap that re-estimates the weights).
#' @param calibration_band number of bootstrap replicates of a pointwise percentile band for the smooth calibration curve (0, the default: no band; 200 is usual). Whole clusters are resampled when \code{cluster} is given; the seed is \code{seed}/\code{rng}. The band is an application of the percentile bootstrap to the curve of Austin et al. (2020) and is offered without a published study of its coverage; a note says so.
#' @param weights case weights, one per subject: a column of \code{data} or a vector (a column name is needed when subjects with missing values in the model are left out). Every measure is the one of the data set in which subject \eqn{i} is repeated \code{weights[i]} times (exact for whole-number weights), including the Kaplan-Meier estimate of the censoring distribution; weights of a sampling design (the inverse of the inclusion probability) estimate the measures of the population. The standard errors use the influence functions, with the weights as part of each subject's data (an extension of the cited estimators, validated against repeated rows and by Monte Carlo). The grouped calibration table forms its risk groups from equal numbers of subjects.
#' @param beyond what to do with \code{times} beyond the last observed time, where no subject is under observation and the censoring weights
#'   cannot be estimated: \code{"warn"} (default) computes them and gives a warning and a note with the reason (the values there are not
#'   interpretable, the other times are not affected, and the integrated Brier score is flagged as contaminated); \code{"drop"} evaluates only
#'   the times inside the follow-up, without a warning (a note lists the times left out).
#' @details
#' \strong{What \code{"auto"} chooses.} The Brier score, the AUC and calibration are always chosen: they evaluate the
#' predicted risk at each horizon and handle censoring and competing risks (Graf et al. 1999; Gerds and Schumacher 2006;
#' Blanche et al. 2013; Gerds et al. 2014). The decision curve is chosen when there is a single horizon. The concordance
#' index measures how well a score that does not depend on time ranks the subjects over the whole follow-up. Such a score
#' exists for a Cox, Fine-Gray or cause-specific Cox model (its linear predictor; for \code{\link{csc}} that of the model of the
#' cause, which ranks the cause-specific hazard and need not order the cumulative incidences) or when you give one (\code{score = });
#' a predicted risk at a time is a different quantity and the concordance index of it is not proper (Blanche et al. 2019).
#' So \code{"auto"} gives the concordance index only when every source has such a score; otherwise it says so and how to supply
#' one, and \code{measures = "cindex"} uses the risk at the first time as the score, with a note. A measure that cannot be
#' computed (no events by a time) is skipped with the reason.
#'
#' \strong{Choosing the measures.} \code{measures} takes any of \code{"brier"}, \code{"auc"}, \code{"calibration"},
#' \code{"decision"} and \code{"cindex"}, alone or together, and only those are computed and shown; the censoring weights are
#' made once and shared. Asking for a measure that \code{"auto"} would skip is allowed and comes with a note (the decision curve
#' of several horizons is drawn at the last one).
#'
#' \strong{Landmark evaluation.} With \code{landmark = s} the assessment is conditional on being event-free and observed at
#' \eqn{s} (van Houwelingen 2007): the subjects with \code{time > s} are kept, their time is counted from \eqn{s} and the
#' censoring weights are estimated on them. The same call evaluates the three landmark supermodels at the landmark \eqn{s}
#' (default \code{times}: the window of the fit).
#'
#' \strong{Reading the measures.} Lower is better for the Brier score (0 is perfect; compare it with the \code{null model} column, the
#' score of giving everyone the same risk) and for the calibration errors ICI, E50 and E90 (0 is perfect). Higher is better for the
#' index of prediction accuracy (IPA, 0 = no better than the null model, negative = worse), for the AUC and for the concordance
#' index (1 is perfect, 0.5 is no better than chance) and for the net benefit of the decision curve (a source helps where its curve
#' is above treating everyone and treating no one). The observed/expected ratio (O/E) should be close to 1: below 1 the risks are
#' predicted too high, above 1 too low. A difference between sources is tested against the one with the lowest Brier score: a positive
#' Brier difference means worse than that reference. The printed output repeats this under each table.
#'
#' \strong{Sensitivity, specificity and predictive values.} With a cutoff \eqn{c} a subject is called positive when the predicted risk is at least \eqn{c}, and a case is a subject who has the event
#' of interest by the time \eqn{t}. \emph{Sensitivity} is the probability of being called positive among the cases (the share of cases found), \emph{specificity} the probability of
#' being called negative among the non-cases (the share of non-cases cleared). The \emph{positive predictive value} (PPV) is the probability of being a case among those called
#' positive (of the subjects who would be treated, the share who needed it), the \emph{negative predictive value} (NPV) the probability of being a non-case among those called negative.
#' Sensitivity and specificity do not depend on how frequent the event is, the predictive values do: a model with the same sensitivity and specificity has a lower PPV and a higher
#' NPV where the event is rarer. A lower cutoff raises sensitivity and NPV and lowers specificity and PPV. Subjects censored before \eqn{t} are handled by the inverse probability
#' of censoring weights, and with competing events a subject with another cause by \eqn{t} is a non-case.
#'
#' \strong{Further measures.} \code{"ibs"} is the integrated Brier score over the given \code{times} (Graf et al. 1999; the trapezoid
#' average of the Brier score, chosen by \code{"auto"} when there are two or more times); its standard error is the average of the influence functions of the Brier scores (see \code{se}). \code{"roc"} is the time-dependent ROC curve at one time (Blanche et al. 2013), whose area is the AUC; draw it with
#' \code{plot(fit, what = "roc")}. \code{"slope"} (asked for explicitly) is the calibration slope at each time: the coefficient of the
#' complementary log-log of the predicted risk in a Fine-Gray model (a Cox model without competing events), 1 = right scale; with competing
#' events no accepted published definition exists, and the output says so in a note. \code{"d"} (asked for explicitly) is the Royston-Sauerbrei
#' \eqn{D} and \eqn{R^2_D} of the prognostic index of each source (Collett 2015, sec. 3.12.1): \eqn{D = \sqrt{8/\pi}} times the coefficient of the normal scores of the
#' index in a Cox model, \eqn{R^2_D = D^2/(D^2 + \pi^2/6)}, with the Wald interval of that coefficient; it is defined for one type of event only (a message otherwise) and
#' not with \code{weights} or \code{cluster}; it does not depend on \code{times}. \code{plot(fit, what = )} draws \code{"calibration"}
#' (risk groups and the smooth curve), \code{"brier"} and \code{"auc"} over time, \code{"roc"}, \code{"risk"} (distribution of the predicted
#' risks) and \code{"decision"}; each plot carries a note on how to read it as its default caption. Every text is an argument
#' (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}: the package text when not given, a string to replace
#' it, \code{NULL} to remove it) and every layer can be switched off without computing again (\code{legend}, \code{reference}: the
#' diagonal, the null model or the chance level; \code{interval}: the bars at each time; \code{band}: the bootstrap band of the
#' calibration curve); \code{col} and \code{lwd} give the colours and line width.
#'
#' \strong{Sources and what is checked.} A source is a model of this package, a \code{risk_input} object, or a model of
#' another package. If \code{assess()} cannot get predictions from an object, or the predictions have the wrong shape (not
#' one row per subject and column per time), are not probabilities, contain missing values or decrease with time like survival
#' probabilities, it stops (or warns) with a message that says what was found and how to give the risks yourself
#' (\code{predict = } or \code{risk_input()}). \code{status} may be a factor (first level = censored), a logical or
#' numbers 0, 1, 2, ....
#'
#' \strong{Evaluate on new data.} Flexible models (random forests, boosting) evaluated on the data they were fitted to look much
#' better than they are; give \code{data} that were not used to fit the model.
#'
#' \strong{Censoring.} The measures weight by the inverse probability of censoring estimated by the Kaplan-Meier
#' estimator of the censoring distribution; this is valid when censoring does not depend on covariates.
#' @section Interpreting the result:
#' Read each table with its direction, printed above it. For example: \emph{Brier 0.180 against 0.181 for the null model, IPA
#' 0.005} means that the model removes 0.5\% of the prediction error of giving every subject the same risk; \emph{AUC 0.55}
#' means that a subject with the event by that time has the higher predicted risk in 55\% of the pairs; \emph{O/E 1.20} means
#' 20\% more events were observed than predicted; \emph{ICI 0.01} means predicted and calibrated risks differ by 1 percentage
#' point on average. None of these is a causal effect, and measures computed on the data of the fit are optimistic (see
#' \code{validation}).
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{give time and status (time = , status = ): ...}}{\code{risk_input()} objects and models of other packages do
#'     not carry the outcome.}
#'   \item{\code{element ... of x is a table or vector of numbers: it needs its times}}{wrap it with
#'     \code{\link{risk_input}(risk, times = )}.}
#'   \item{\code{element ... of x is the result of km() ...}}{curves by group predict no risk for each subject; give a
#'     regression model or a \code{risk_input()} object.}
#'   \item{\code{validation: ... cannot be refitted from its stored call}}{see \code{fit}.}
#'   \item{\code{the data have delayed entry ...}}{measures from time 0 are refused; give \code{landmark = s}.}
#'   \item{\code{landmark = s: only n of N subjects are still at risk ...}}{choose an earlier \eqn{s}; at least 20 are needed.}
#'   \item{\code{risk must be probabilities in [0, 1]}}{give risks (cumulative incidences), not linear predictors or
#'     percentages.}
#'   \item{\code{the sources need different names (name the list)}}{name the elements of \code{x}.}
#'   \item{\code{measures = "ibs" needs two or more times}}{the integrated Brier score averages over times.}
#'   \item{\code{every time is beyond the last observed time}, or the warning \code{assess(): ...}}{choose \code{times}
#'     within the follow-up; see \code{beyond}.}
#'   \item{A warning that censoring depends on covariates}{give a model for the censoring distribution in
#'     \code{censoring}.}
#'   \item{\code{Measures not computed}}{the measure does not suit the data or the input; the reason is printed with it.}
#' }
#' @section Works with:
#' \code{x} takes models of the package, \code{\link{risk_input}} objects and models of other packages. The result has
#' \code{print()}, \code{summary()}, \code{as.data.frame()} (\code{what = } for the further blocks), \code{plot()},
#' \code{ggplot2::autoplot()} and \code{\link{sx_references}}. It is not a model: \code{predict()} and \code{coef()} are not
#' defined, and it cannot be passed to \code{\link{compare_models}}, which needs a formula or the models themselves.
#' @section Validation:
#' The measures equal those of \code{riskRegression::Score} (Brier score, AUC), of \code{survival::survfit} (observed risk) and
#' of \code{survival::concordance} to rounding error; the comparisons are in the validation suite of the package (directory
#' \code{validation}).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{RiskAssessment}: \code{table} (a row per source and time), \code{calibration},
#'   \code{decision}, \code{concordance}, \code{measures}, \code{skipped} (measure and reason) and \code{notes}.
#'   \code{print()}, \code{summary()}, \code{as.data.frame()} and \code{plot()} (calibration and decision curves).
#' @references
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic classification schemes for
#' survival data. Statistics in Medicine 18:2529-2545.
#'
#' Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year predicted risks.
#' Biostatistics 20:347-357.
#'
#' All references: \code{sx_references("assess")}.
#' @seealso \code{\link{risk_input}}, \code{\link{brier_score}}, \code{\link{auc_t}}, \code{\link{calibration}},
#'   \code{\link{decision_curve}}, \code{\link{cindex}}, \code{\link{compare_models}}
#' @examples
#' set.seed(2)
#' n <- 400
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' fit <- fg(Event(time, status) ~ x, d)
#' assess(fit, data = d, times = c(1, 2))
#' ## risks from elsewhere
#' p <- predict(fit, d, times = 2)[, 1]
#' assess(risk_input(p, times = 2, label = "external"), time = d$time, status = d$status)
#' ## only one measure
#' assess(fit, data = d, times = c(1, 2), measures = "brier")
#' ## a landmark supermodel, evaluated at landmark 1 for the window of 2 after it
#' lm <- landmark(Event(time, status) ~ x, d, landmarks = c(0.5, 1, 1.5), horizon = 2, model = "fg")
#' assess(lm, time = d$time, status = d$status, data = d, landmark = 1, measures = c("brier", "auc"))
#' @aliases RiskAssessment
#' @export
assess <- function(x, time = NULL, status = NULL, data = NULL, times = NULL, cause = NULL, measures = "auto", groups = 10L,
                   level = 0.95, thresholds = seq(0, 0.5, by = 0.01), predict = NULL, score = NULL, censoring = NULL,
                   check_censoring = TRUE, landmark = NULL, cindex_method = c("harrell", "uno"), cindex_tied_censoring = c("control", "exclude"), tau = Inf, fit = NULL, validation = c("none", "cv", "bootstrap"), folds = 5L, B = 200L,
                   seed = NULL, rng = c("R", "core"), cluster = NULL, beyond = c("warn", "drop"), weights = NULL, calibration_band = 0L, se = c("estimated", "conservative"),
                   by = NULL, cutoffs = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  env <- parent.frame()
  se <- match.arg(se)
  if (!is.null(landmark) && (!is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0))
    stop("landmark must be one finite, non-negative time", call. = FALSE)
  inputs <- .assess_inputs(x, landmark)
  pf <- .assess_named(predict, names(inputs), "predict", is.function)
  sf <- .assess_named(score, names(inputs), "score", function(v) is.function(v) || is.numeric(v))
  validation <- match.arg(validation); rng <- match.arg(rng); beyond_how <- match.arg(beyond)
  fits <- .assess_fit_list(fit, names(inputs))
  # without fit = the models are refitted from their stored calls (.assess_refit), once the data and times are known
  refit <- validation != "none" && is.null(fits)
  if (refit && !any(vapply(inputs, function(i) is.call(tryCatch(i@model_call, error = function(e) NULL)) && !S7::S7_inherits(i, SurvXRisk), logical(1))))
    stop("validation = \"", validation, "\" needs fit = function(data), which fits the model to a training set and returns a model (or a list of such functions named like the sources)", call. = FALSE)
  if (validation == "none" && !is.null(fits)) stop("fit = is used only with validation = \"cv\" or \"bootstrap\"", call. = FALSE)
  if (validation != "none" && !is.null(landmark)) stop("validation by refitting is not available with landmark =: the models of the whole follow-up are refused there and a landmark supermodel is fitted on stacked data; validate it with fit = on the whole data instead", call. = FALSE)
  cindex_method <- match.arg(cindex_method)
  cindex_tied_censoring <- match.arg(cindex_tied_censoring)
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0) stop("tau must be one positive time (Inf: the whole follow-up)", call. = FALSE)
  all_m <- c("brier", "ibs", "auc", "calibration", "slope", "decision", "roc", "cindex", "d", "threshold")
  auto <- identical(measures, "auto")
  if (!auto) measures <- .sx_check_measures(measures, all_m)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  groups <- as.integer(groups)
  if (length(groups) != 1L || is.na(groups) || groups < 2L) stop("groups must be a whole number >= 2", call. = FALSE)
  # the cause
  rcause <- unique(vapply(Filter(function(i) S7::S7_inherits(i, SurvXRisk), inputs), function(i) i@cause, integer(1)))
  if (length(rcause) > 1L) stop("the risk_input objects refer to different causes (", paste(rcause, collapse = ", "), ")", call. = FALSE)
  if (is.null(cause)) cause <- if (length(rcause)) rcause else 1L
  cause <- as.integer(cause)
  if (length(rcause) && !identical(rcause, cause)) stop("cause = ", cause, " but the risk_input objects are for cause ", rcause, call. = FALSE)
  # outcome and evaluation data
  if (!is.null(landmark) && (is.null(time) != is.null(status) ||
      (is.null(time) && any(vapply(inputs, function(i) .assess_is_landmark_model(i) || S7::S7_inherits(i, SurvXRisk), logical(1))))))
    stop("with landmark = give time and status (the outcome of the whole follow-up, counted from the origin of the data): ",
         "the evaluation keeps the subjects still at risk at the landmark and counts the time from it", call. = FALSE)
  oc <- .assess_outcome(inputs, time, status, data)
  entry <- .assess_entry(inputs, oc$data, length(oc$time))
  if (is.null(landmark)) .sx_refuse_entry("assess", entry)
  K_all <- max(oc$status)
  # an fg() model models one cause: for the risk after the landmark the other causes are fitted too (.sx_fg_all_causes)
  fg_others <- character(0)
  if (!is.null(landmark) && K_all > 1L) for (i in seq_along(inputs)) {
    m <- inputs[[i]]
    if (!S7::S7_inherits(m, FineGrayFit) || S7::S7_inherits(m, LandmarkSuperFit) || !is.null(pf[[names(inputs)[i]]])) next
    attr(inputs[[i]], "sx_causes") <- .sx_fg_all_causes(m, K_all, list(function() eval(m@model_call$data, env), function() data), env, names(inputs)[i])
    fg_others <- c(fg_others, names(inputs)[i])
  }
  time <- oc$time; status <- oc$status; d <- oc$data; n <- length(time)
  des <- .assess_design(weights, cluster, d, n, "assess")
  keep <- NULL; n_all <- n
  if (!is.null(landmark)) {
    # subjects event-free and under observation at the landmark; time counted from it (van Houwelingen 2007, sec. 2)
    at_risk <- .sx_cmp("gt", time, landmark)
    # delayed entry: only the subjects under observation by the landmark
    if (length(entry)) at_risk <- at_risk & .sx_cmp("le", entry, landmark)
    keep <- which(at_risk)
    if (length(keep) < 20L) stop("landmark = ", format(landmark), ": only ", length(keep), " of ", n, " subjects are still at risk at that time (at least 20 are needed)", call. = FALSE)
    time <- .sx_ew("sub", time[keep], landmark); status <- status[keep]
    if (!is.null(d)) d <- d[keep, , drop = FALSE]
    n <- length(keep)
    des <- .assess_design_sub(des, keep, "assess")
  }
  if (!any(status == cause)) stop("no subject has the cause ", cause, " in the data", call. = FALSE)
  # times
  rt <- lapply(Filter(function(i) S7::S7_inherits(i, SurvXRisk), inputs), function(i) i@times)
  fixed <- unlist(lapply(inputs, function(i) if (S7::S7_inherits(i, BinRegFit)) i@horizon
                                             else if ((S7::S7_inherits(i, LandmarkSuperFit) || S7::S7_inherits(i, LandmarkSuperCSCFit)) && !is.null(i@horizon)) i@horizon
                                             else if (S7::S7_inherits(i, PseudoGLMFit) && i@type %in% c("cuminc", "survival")) i@times))
  if (is.null(times)) {
    times <- if (length(rt) && length(rt) == length(inputs)) Reduce(intersect, rt)
             else if (length(fixed)) unique(fixed)   # models fitted at given times are evaluated there
             else .sx_signif(.sx_quantile(time[status == cause], c(0.25, 0.5, 0.75), type = 1L), 2L)
    times <- sort(unique(times))
    if (!length(times)) stop("the risk_input objects have no time in common; give times =", call. = FALSE)
  }
  times <- sort(unique(as.double(times)))
  if (any(!is.finite(times)) || any(times <= 0)) stop("times must be positive numbers", call. = FALSE)
  nt <- length(times)
  # the censoring weights are defined only while subjects are still under observation (Gerds and Schumacher 2006; Gerds et al. 2014)
  tmax <- .sx_reduce("max", time)
  beyond <- .sx_cmp("gt", times, tmax)
  beyond_note <- NULL
  if (any(beyond) && beyond_how == "drop") {
    # beyond = "drop": only the times inside the follow-up are evaluated; no warning, the note says which times were left out
    if (all(beyond)) stop("every time is beyond the last observed time (", format(tmax), "): there is nothing to evaluate; give times up to ", format(tmax),
                          " or use beyond = \"warn\" to compute them with a warning", call. = FALSE)
    beyond_note <- paste0("beyond = \"drop\": the time", if (sum(beyond) > 1L) "s " else " ", paste(format(times[beyond]), collapse = ", "),
                          " lie", if (sum(beyond) == 1L) "s" else "", " beyond the last observed time (", format(tmax),
                          if (!is.null(landmark)) ", counted from the landmark", ") and were left out, because no subject is under observation there")
    times <- times[!beyond]; nt <- length(times); beyond <- rep(FALSE, nt)
  } else if (any(beyond)) {
    # computed as asked, but flagged: the values at these times are not reliable (the other times are not affected)
    bt <- paste(format(times[beyond]), collapse = ", ")
    beyond_note <- paste0("UNRELIABLE VALUES at time ", bt, ": it is beyond the last observed time (", format(tmax), if (!is.null(landmark)) ", counted from the landmark", "). ",
                          "No subject is under observation there, so the data carry no information on that period and the censoring weights cannot be estimated; ",
                          "the numbers shown for ", if (sum(beyond) > 1L) "these times" else "this time", " (Brier score, IPA, AUC, calibration) depend on how the weights are extended and should not be interpreted. ",
                          "The values at the times up to ", format(tmax), " are not affected (beyond = \"drop\" leaves such times out)")
    warning("assess(): ", beyond_note, call. = FALSE)
  }
  # risks: a list of n x nt matrices
  labs <- names(inputs)
  notes <- character(0)
  if (!is.null(beyond_note)) notes <- c(notes, beyond_note)
  if (!is.null(landmark)) notes <- paste0("landmark ", format(landmark), ": ", n, " of ", n_all, " subjects are event-free and under observation at that time; ",
                                          "times are counted from the landmark and risks are those of the window after it")
  risks <- lapply(seq_along(inputs), function(k) {
    r <- .assess_risk(inputs[[k]], d, times, cause, n, labs[k], pf[[labs[k]]], landmark, keep, n_all, K_all)
    if (!is.null(attr(r, "note"))) notes <<- c(notes, attr(r, "note"))
    attr(r, "note") <- NULL
    r
  })
  names(risks) <- labs
  M <- length(risks)
  if (length(fg_others)) notes <- c(notes, paste0(paste(fg_others, collapse = ", "), ": the risk after the landmark needs every cause; the other causes were fitted by fg() ",
                                                  "with the same formula on the data of the model and the incidences made coherent (cif_coherent(); an extension)"))
  for (k in seq_len(M)) for (j in seq_len(nt)) {
    rj <- risks[[k]][, j]
    if (.sx_reduce("min", rj) == .sx_reduce("max", rj))
      notes <- c(notes, paste0(labs[k], " at time ", format(times[j]), ": every subject has the same predicted risk, so the model does not discriminate ",
                               "(AUC 0.5 by convention, with no spread to estimate; the calibration groups cannot be formed, so ICI, E50 and E90 are missing)"))
  }
  events <- vapply(times, function(t) .sx_reduce("sum", .sx_ew("and", .sx_ew("eq", status, cause), .sx_ew("le", time, t))), numeric(1))
  if (any(events < 5)) notes <- c(notes, paste0("fewer than 5 subjects have the cause by time ", paste(format(times[events < 5]), collapse = ", "),
                                              ": the estimates at those times are unstable"))
  if (any(status > 0L & status != cause)) notes <- c(notes, "competing events present: risks are cumulative incidences of the cause; the measures are those for competing risks (Blanche et al. 2013; Gerds et al. 2014)")
  gr <- as.integer(.sx_ew("pmin", groups, .sx_ew("idiv", n, 20)))
  if (gr < groups) { notes <- c(notes, paste0("groups reduced from ", groups, " to ", gr, " (at least 20 subjects per calibration group)")); groups <- max(gr, 2L) }
  # choice of measures
  chosen <- character(0); skipped <- data.frame(measure = character(0), reason = character(0), stringsAsFactors = FALSE)
  skip <- function(m, why) skipped[nrow(skipped) + 1L, ] <<- list(m, why)
  want <- if (auto) c("brier", "ibs", "auc", "calibration", "decision", "roc", "cindex") else measures
  for (m in want) {
    if (m == "roc" && nt > 1L) {
      if (auto) { skip(m, "a ROC curve is drawn at one time; call assess() with one time"); next }
      notes <- c(notes, paste0("ROC curve at the last time, ", format(times[nt]), " (a ROC curve has one time)"))
    }
    if (m == "ibs" && nt < 2L) {
      if (auto) { skip(m, "the integrated Brier score averages the Brier score over several times: give two or more times"); next }
      stop("measures = \"ibs\" needs two or more times (the integrated Brier score averages the Brier score over the times)", call. = FALSE)
    }
    if (m == "ibs" && auto && !("brier" %in% want)) next
    if (m == "decision" && nt > 1L) {
      if (auto) { skip(m, "a decision curve needs one horizon; call assess() with one time, or decision_curve()"); next }
      notes <- c(notes, paste0("decision curve at the last time, ", format(times[nt]), " (a decision curve has one horizon)"))
    }
    if (m == "cindex" && auto) {
      has_score <- vapply(seq_along(inputs), function(k) !is.null(.assess_score(inputs[[k]], sf[[labs[k]]], d, cause, n)$score), logical(1))
      if (!all(has_score)) {
        skip(m, paste0("the concordance index ranks by a score that does not depend on the time (a linear predictor) over the whole follow-up; ",
                       "none was found for ", paste(labs[!has_score], collapse = ", "), " and a risk at one time is not proper for it (Blanche et al. 2019). ",
                       "Give the score with score = (a vector or a function(object, newdata) per source), or ask for measures = \"cindex\" to use the risk at the first time"))
        next
      }
    }
    chosen <- c(chosen, m)
  }
  # the validation by refitting covers the measures asked for, among those it can refit
  val_m <- if (validation != "none") intersect(chosen, c("brier", "auc", "calibration", .assess_extra_names))
  if (validation != "none" && !length(val_m))
    stop("validation = \"", validation, "\" refits for the Brier score (with IPA), the AUC, calibration (O/E, ICI), the calibration slope, D, the concordance index and the values at cutoffs",
         "; measures = ", paste0("\"", chosen, "\"", collapse = ", "), " asks none of them: add one, or leave validation out", call. = FALSE)
  by <- .sx_check_by(by, chosen, "assess()")
  level_z <- level
  cw <- .assess_weights(censoring, time, status, d, times, cause, n, check_censoring, des$w)
  notes <- c(notes, cw$notes, .assess_design_notes(des))
  wt <- des$w; clc <- des$cl
  cens_arg <- if (se == "estimated") cw$cens else NULL    # the estimation of the censoring distribution enters the standard errors (the weights of a user are taken as known)
  if (any(c("brier", "auc", "ibs") %in% chosen))
    notes <- c(notes, if (!is.null(cens_arg)) paste0("standard errors of the Brier score, AUC and integrated Brier score include the estimation of the censoring distribution (",
                                                      c("marginal Kaplan-Meier", "Kaplan-Meier within strata", "Cox model")[cens_arg$type], "; Blanche et al. 2013, influence function of the censoring model",
                                                      if (!is.null(wt) || !is.null(clc)) "; with case weights or clusters an extension of that result, project rule 10(c)" else "", "); se = \"conservative\" takes the weights as known and gives larger values")
               else if (se == "estimated") "standard errors: the censoring weights were supplied by the user, so their estimation cannot be included; they are taken as known (conservative)"
               else "standard errors take the censoring weights as known (se = \"conservative\"): conservative, larger than those that re-estimate the weights")
  A <- NULL
  if (any(c("brier", "auc", "calibration") %in% chosen)) {
    # the blocks asked for; with several sources the Brier score is also made for the AUC, as it names the reference of the differences
    mask <- 1L * ("brier" %in% chosen || "ibs" %in% chosen || (M > 1L && "auc" %in% chosen)) + 2L * ("auc" %in% chosen) + 4L * ("calibration" %in% chosen)
    A <- .sx_assess(time, status, risks, times, cause, groups, level_z, cw$W, mask, wt, clc, cens_arg)
  }
  ibs <- NULL
  if ("ibs" %in% chosen) {
    if (any(beyond)) notes <- c(notes, "the integrated Brier score averages over all the times given, including those beyond the last observed time: it is contaminated by their unreliable values; use times up to the last observed time for it")
    ib <- .sx_assess_integrated(time, status, risks, times, cause, level_z, cw$W, wt, clc, cens_arg)
    ibs <- .df(list(source = labs, ibs = ib$a[1L, ], se = ib$a[2L, ], lower = ib$a[3L, ], upper = ib$a[4L, ], ibs_null = ib$a[5L, ], ipa = ib$a[6L, ],
                    diff = ib$a[7L, ], diff_se = ib$a[8L, ], diff_p = ib$a[9L, ]))
    attr(ibs, "reference") <- if (M > 1L && !is.na(ib$ref)) labs[ib$ref] else NA_character_
    attr(ibs, "range") <- c(times[1L], times[nt])
    notes <- c(notes, paste0("integrated Brier score: the trapezoid average of the Brier score over the ", nt, " times given (", format(times[1L]), " to ",
                             format(times[nt]), "); its standard error is the average of the influence functions of the Brier scores (an extension of Graf et al. 1999, as for the Brier score at one time; see the note on the standard errors for the treatment of the censoring weights); ",
                             "use a fine grid of times for an accurate integral"))
  }
  tab <- .assess_build_table(labs, times, A, chosen, M)
  if (M > 1L && !is.null(A) && length(by) && by != "brier") {
    best <- .sx_best(by, if (by == "auc") tab$auc, if (by == "ibs") ibs$ibs, M, nt)
    tab <- .sx_rebase(tab, best, "", time, status, times, cause, risks, cw$W, wt, clc, cens_arg)
  }
  # one seed for every random step of the call: with seed = NULL it is drawn once and recorded
  if (is.null(seed) && (calibration_band > 0L || validation != "none" || !is.null(cutoffs))) seed <- .sx_seed_used <- .resolve_seed(NULL, rng, need = TRUE)
  cal <- NULL
  if ("calibration" %in% chosen) {
    band_seed <- if (calibration_band > 0L) .resolve_seed(seed, rng, need = TRUE) else NULL; if (!is.null(band_seed)) .sx_seed_used <- band_seed
    if (calibration_band > 0L) notes <- c(notes, paste0("calibration band: pointwise ", format(100 * level), "% percentile bootstrap interval of the smooth calibration curve (", calibration_band,
                                                        " replicates, resampling ", if (is.null(clc)) "subjects" else "whole clusters", "; Efron and Tibshirani 1993 applied to the curve of Austin et al. 2020). ",
                                                        "No published study validates its coverage for censored or competing-risks data; read it as an indication of the uncertainty of the curve"))
    cal <- lapply(seq_len(M), function(k) lapply(seq_len(nt), function(j) calibration(time, status, risks[[k]][, j], times[j], cause, groups, level, weights = wt, cluster = clc, band = calibration_band, seed = band_seed)))
    names(cal) <- labs
  }
  dec <- NULL
  if ("decision" %in% chosen) {
    tj <- times[nt]
    dec <- decision_curve(lapply(risks, function(r) r[, nt]), time, status, t = tj, cause = cause, thresholds = thresholds, weights = wt)
  }
  roc <- NULL
  if ("roc" %in% chosen) {
    jr <- nt
    wcol <- if (is.null(cw$W)) NULL else as.double(cw$W)[((jr - 1L) * n + 1L):(jr * n)]
    roc <- lapply(seq_len(M), function(k) .sx_roc(time, status, risks[[k]][, jr], times[jr], cause, wcol, wt))
    names(roc) <- labs
    attr(roc, "time") <- times[jr]
  }
  slope <- NULL
  if ("slope" %in% chosen) {
    zq <- .sx_qnorm(.sx_upper_prob(level))
    slope <- do.call(rbind, lapply(seq_len(M), function(k) do.call(rbind, lapply(seq_len(nt), function(j) {
      s <- .assess_slope(time, status, risks[[k]][, j], cause, zq, wt, clc)
      .df(list(source = labs[k], time = times[j], slope = s[1L], se = s[2L], lower = s[3L], upper = s[4L]))
    }))))
    notes <- c(notes, if (any(status > 0L & status != cause))
      paste0("calibration slope: competing events are present, and no accepted published definition of a calibration slope exists for a cumulative incidence; ",
             "it is the coefficient of the complementary log-log of the predicted risk in a Fine-Gray model for the cause (the model on which the smooth calibration curve of ",
             "Austin et al. 2020 is built), offered without established literature: read it as a descriptive summary of how stretched the risks are, 1 = right scale")
      else paste0("calibration slope: the coefficient of the complementary log-log of the predicted risk in a Cox model for the event (the model of the smooth calibration curve, ",
                  "Austin et al. 2020); 1 = right scale; it is an application of that model, not a published measure with its own inference, and its interval is the Wald interval of the model"))
    if (anyNA(slope$slope)) notes <- c(notes, "calibration slope: missing where the predicted risks are constant or the model could not be fitted")
    # one row per source and time, as the table
    tab$slope <- slope$slope; tab$slope_se <- slope$se; tab$slope_lower <- slope$lower; tab$slope_upper <- slope$upper
  }
  val <- NULL
  if (validation != "none") {
    if (is.null(d)) stop("validation by refitting needs data (data = ): the training sets are rows of it", call. = FALSE)
    vx <- list(inputs = inputs, sf = sf, ctx = list(cutoffs = sort(unique(as.double(cutoffs))), z = .sx_qnorm(.sx_upper_prob(level)), level = level,
                                                    method = cindex_method, tau = tau, tied = cindex_tied_censoring))
    if (refit) fits <- .assess_refit_list(inputs, labs, risks, d, times, cause, pf, env)
    val <- .assess_validate(fits, labs, risks, d, time, status, times, cause, pf, validation, folds, B, .resolve_seed(seed, rng, need = TRUE), groups, level_z, cluster, wt, clc, val_m, vx)
    notes <- c(notes, val$notes)
  }
  conc <- NULL
  if ("cindex" %in% chosen) {
    conc <- do.call(rbind, lapply(seq_len(M), function(k) {
      sc <- .assess_score(inputs[[k]], sf[[labs[k]]], d, cause, n)
      if (is.null(sc$score)) {
        sc <- list(score = as.double(risks[[k]][, 1L]), how = paste0("the risk at time ", format(times[1L])))
        notes <<- c(notes, paste0(labs[k], ": no time-free score found, the concordance index uses the risk at time ", format(times[1L]),
                                  " as the score (not proper for risks at a time, Blanche et al. 2019); give score = to use a linear predictor"))
      } else notes <<- c(notes, paste0(labs[k], ": concordance index of ", sc$how))
      ci <- cindex(sc$score, time, status, cause = cause, method = cindex_method, tau = tau, level = level, weights = wt, cluster = clc,
                   tied_censoring = cindex_tied_censoring)
      .df(list(source = labs[k], concordance = ci$concordance, se = ci$se, lower = ci$lower, upper = ci$upper, pairs = ci$counts[["pairs"]]))
    }))
  }
  thr <- NULL
  if ("threshold" %in% chosen) {
    tt <- .assess_threshold(risks, labs, times, time, status, cause, cutoffs, cw$W, wt, clc, level, B, .resolve_seed(seed, rng, need = TRUE))
    thr <- tt$table; notes <- c(notes, tt$notes)
  } else if (!is.null(cutoffs)) stop("cutoffs = is used only with measures = \"threshold\"", call. = FALSE)
  dst <- NULL
  if ("d" %in% chosen) {
    dd <- .assess_dstat(chosen, inputs, sf, d, labs, risks, times, time, status, cause, n, level, wt, clc)
    dst <- dd$table; notes <- c(notes, dd$notes)
  }
  RiskAssessment(model_call = cl, settings = .sx_settings(), table = tab, calibration = cal, decision = dec, concordance = conc, measures = chosen, skipped = skipped,
                 notes = unique(notes), labels = labs, times = times, cause = cause, n = as.integer(n), events = events, level = level,
                 groups = as.integer(groups), censoring = cw$info, landmark = landmark, integrated = ibs,
                 by = by, pairs_data = if (M > 1L) list(time = time, status = status, W = cw$W, wt = wt, cl = clc, cens = cens_arg),
                 cindex_info = if ("cindex" %in% chosen) list(method = cindex_method, tau = tau, tied_censoring = cindex_tied_censoring) else NULL, roc = roc, slope = slope, dstat = dst, threshold = thr, risks = risks, validation = val)
}

# Royston-Sauerbrei D and R2_D of every source (core: sc_dstat; Collett 2015, sec. 3.12.1); the prognostic index is the score of the concordance
# index. One event type only: no published definition for competing risks
.assess_dstat <- function(chosen, inputs, sf, d, labs, risks, times, time, status, cause, n, level, wt, clc) {
  if (any(status > 0L & status != 1L) || cause != 1L)
    stop("measures = \"d\": D and R2_D are defined for one type of event (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1) and no published definition exists for competing risks; ",
         "use measures = \"auc\", \"brier\" or \"cindex\" with competing events", call. = FALSE)
  if (!is.null(wt) || !is.null(clc))
    stop("measures = \"d\": D and R2_D are not defined with weights = or cluster = (no published form); drop them for this measure", call. = FALSE)
  notes <- character(0)
  rows <- lapply(seq_along(inputs), function(k) {
    sc <- .assess_score(inputs[[k]], sf[[labs[k]]], d, cause, n)
    if (is.null(sc$score)) {
      sc <- list(score = as.double(risks[[k]][, 1L]), how = paste0("the risk at time ", format(times[1L])))
      notes <<- c(notes, paste0(labs[k], ": no linear predictor found, D uses the risk at time ", format(times[1L]), " as the prognostic index; give score = to use a linear predictor"))
    } else notes <<- c(notes, paste0(labs[k], ": D of ", sc$how))
    r <- .sx_dstat(time, status, sc$score, level)
    .df(list(source = labs[k], D = r[1L], se = r[2L], lower = r[3L], upper = r[4L], r2 = r[5L], r2_lower = r[6L], r2_upper = r[7L]))
  })
  notes <- c(notes, paste0("D and R2_D: Royston and Sauerbrei (2004) as described by Collett (2015, sec. 3.12.1): D is sqrt(8/pi) times the coefficient of the normal scores of the prognostic index in a Cox model; ",
                           "the interval is the Wald interval of that coefficient, and that of R2_D follows from it; no published test compares two values of D"))
  list(table = do.call(rbind, rows), notes = notes)
}

# the sources as a named list: risk_input() objects, models of this package, or models of other packages (any object with a method
# that gives predicted risks, see assess())
.assess_inputs <- function(x, landmark = NULL) {
  is_plain_list <- identical(class(x), "list")
  is_src <- function(i) S7::S7_inherits(i, SurvXRisk) || (S7::S7_inherits(i) && !S7::S7_inherits(i, RiskAssessment)) ||
    (!is.null(i) && !is.numeric(i) && !is.logical(i) && !is.character(i) && !is.data.frame(i) && !identical(class(i), "list"))
  if (!is_plain_list && is_src(x)) x <- list(x)
  if (!is.list(x) || !length(x)) stop("x must be a fitted model, a risk_input() object, or a list of them", call. = FALSE)
  for (i in seq_along(x)) {
    if (is.numeric(x[[i]]) || is.data.frame(x[[i]])) stop("element ", i, " of x is a table or vector of numbers: it needs its times, wrap it with risk_input(risk, times = )", call. = FALSE)
    if (!is_src(x[[i]])) stop("element ", i, " of x is neither a fitted model nor a risk_input() object (it is of class '", class(x[[i]])[1L], "')", call. = FALSE)
  }
  for (i in seq_along(x)) .assess_refuse(x[[i]], i, landmark)
  nm <- names(x)
  if (is.null(nm)) nm <- rep("", length(x))
  for (i in which(nm == "")) nm[i] <- if (S7::S7_inherits(x[[i]], SurvXRisk) && x[[i]]@label != "risk") x[[i]]@label
                                       else if (S7::S7_inherits(x[[i]], SurvXRisk)) paste0("risk ", i)
                                       else paste0(class(x[[i]])[1L], if (length(x) > 1L) paste0(" ", i) else "")
  if (anyDuplicated(nm)) stop("the sources need different names (name the list)", call. = FALSE)
  names(x) <- nm
  x
}

# objects of this package that assess() cannot evaluate, each with the reason and the way out (project rule 13)
.assess_refuse <- function(obj, i, landmark = NULL) {
  if (!S7::S7_inherits(obj) || S7::S7_inherits(obj, SurvXRisk)) return(invisible(NULL))
  what <- function(cls, fn) paste0("element ", i, " of x is the result of ", fn, "(), of class '", cls, "'")
  if (is.null(landmark) && .assess_is_landmark_model(obj))
    stop(what(class(obj)[1L], "landmark"), ", a landmark supermodel: it predicts the risk in the window after a landmark s for subjects still event-free at s, ",
         "so it cannot be scored against the outcome of the whole follow-up. Evaluate it at one landmark with assess(fit, time = , status = , data = , landmark = s): ",
         "the subjects still at risk at s are kept and the time is counted from s", call. = FALSE)
  est <- list(KMFit = "km", AJFit = "aj", LandmarkFit = "landmark", RMTLFit = "rmtl")
  for (cl in names(est)) if (S7::S7_inherits(obj, get(cl)))
    stop(what(cl, est[[cl]]), ", which is an estimator of curves by group and predicts no risk for each subject. ",
         "To evaluate a prediction rule give a regression model (cox, fg, csc, directcif, ...) or risk_input(matrix, times = )", call. = FALSE)
  oth <- list(SurvXMultiROC = c("roc_multiclass", "an analysis of an outcome with several classes, not a prediction of a time to an event"),
              SurvXROCReg = c("roc_reg", "a description of the accuracy of a marker, not a prediction for each subject: use a model or the marker itself"),
              SurvXCausalForest = c("causal_forest", "a model of the effect of a treatment, not of the risk of an event: assess() a regression model or rforest()"),
              TimeEffects = c("time_effects", "a description of how the effects of a fitted model change with time: assess() the model it was made from"),
              AdjustedRisk = c("adjusted_risk", "a population-average risk under each treatment, not a prediction for each subject: assess() the outcome model it used"),
              HazardFit = c("hazard_np", "a smoothed hazard curve, not a prediction for each subject"),
              TurnbullFit = c("turnbull", "an estimator for interval-censored data: the outcome of assess() is an exact time and status"),
              PHTest = c("ph_test", "a test of proportional hazards: assess() the model that was tested"),
              ModelComparison = c("compare_models", "a table of comparisons: give the models themselves, in a named list"),
              ModelScan = c("model_scan", "a table of comparisons: give the models themselves, in a named list"),
              FitSummary = c("summary", "a table of estimates: give the model itself"),
              RiskAssessment = c("assess", "an assessment already made: give the models or risk_input() objects"),
              SurvXROC = c("roc_curve", "an ROC analysis already made: give the models, risk_input() objects or markers"),
              SurvXSeparable = c("separable_effects", "population-average cumulative incidences under the four combinations of the treatment components, not a prediction for each subject"),
              SurvXPower = c("sample_size_surv", "a sample size or power calculation, not a prediction"),
              SurvXSim = c("sim_surv", "simulated data with their truth, not a fitted model: fit a model to x$data and give the fit, with data = the same or a new simulated data set"),
              SurvXSimDescription = c("sim_describe", "a description of a simulation, not a prediction"),
              SurvXSimStudy = c("sim_study", "a summary of repeated simulations, not a prediction"),
              LinkTest = c("link_test", "a test of the link of a model: assess() the model that was tested"),
              CumResidTest = c("cum_resid_test", "a test of the fit of a model: assess() the model that was tested"),
              SurvXGSDesign = c("gs_design", "the design of a trial, not a prediction"),
              SurvXAdaptiveDesign = c("adaptive_design", "the design of a trial, not a prediction"),
              SurvXAdaptiveAnalysis = c("adaptive_analysis", "the analysis of a trial, not a prediction for each subject"),
              SurvXCoherentCIF = c("cif_coherent", paste0("adjusted incidences of the subjects given to it, not a model that predicts for new data: assess() the separate ",
                                                          "fits, or give the coherent incidences of the evaluation subjects as risk_input(matrix, times = )")),
              SurvXTermValue = c("term_value", paste0("a table of the change of fit, prediction and estimates when a term is changed, not a prediction: assess() the model itself, ",
                                                      "or the model without the term (x@model_call shows how it was called)")),
              SurvXModelGuide = c("model_guide", paste0("a table of recommendations for a question, not a model or a prediction: fit the model it recommends and assess() that ",
                                                         "(x@model_call shows how the guide was called)")),
              SurvXPredictiveBound = c("predictive_bound", paste0("a time below which the event does not occur with a stated probability, not a risk: assess() the model it is built on ",
                                                                   "(x@fit); the coverage of the bound is checked on new subjects with predict(x, newdata)")))
  if (S7::S7_inherits(obj, SurvXPower) && identical(obj@settings$type, "roc")) oth$SurvXPower[1L] <- "roc_power"
  for (cl in names(oth)) if (S7::S7_inherits(obj, get(cl)))
    stop(what(cl, oth[[cl]][1L]), ", ", oth[[cl]][2L], call. = FALSE)
  invisible(NULL)
}

# predicted risks of the models whose predict() does not give an n x times matrix of risks of the cause (project rule 13)
.assess_is_landmark_model <- function(inp)
  S7::S7_inherits(inp, LandmarkSuperFit) || S7::S7_inherits(inp, LandmarkSuperCSCFit) || S7::S7_inherits(inp, LandmarkSuperBinFit)

.assess_special <- function(inp, d, times, cause, lab, landmark = NULL) {
  if (!is.null(landmark) && .assess_is_landmark_model(inp)) {
    if (S7::S7_inherits(inp, LandmarkSuperBinFit)) {
      if (!identical(as.integer(inp@cause), as.integer(cause)))
        stop(lab, ": the landmark model is for cause ", inp@cause, " but cause = ", cause, " is evaluated", call. = FALSE)
      if (length(times) != 1L || !isTRUE(all.equal(times, inp@horizon)))
        stop(lab, ": a direct binomial landmark model gives the risk in one window, ", format(inp@horizon), " after the landmark; evaluate it with times = ",
             format(inp@horizon), call. = FALSE)
      return(matrix(as.double(stats::predict(inp, d, landmark = landmark, type = "risk")), ncol = 1L))
    }
    if (S7::S7_inherits(inp, LandmarkSuperCSCFit)) return(as.matrix(stats::predict(inp, d, landmark = landmark, times = times, cause = cause)))
    if (!identical(as.integer(inp@cause), as.integer(cause)))
      stop(lab, ": the landmark model is for cause ", inp@cause, " but cause = ", cause, " is evaluated", call. = FALSE)
    return(as.matrix(stats::predict(inp, d, landmark = landmark, times = times)))
  }
  if (S7::S7_inherits(inp, BinRegFit)) {
    if (!identical(as.integer(inp@cause), as.integer(cause)))
      stop(lab, ": the direct binomial model is for cause ", inp@cause, " but cause = ", cause, " is evaluated", call. = FALSE)
    if (length(times) != 1L || !isTRUE(all.equal(times, inp@horizon)))
      stop(lab, ": a direct binomial model (cifreg_binom) models the risk at one time, ", format(inp@horizon),
           "; evaluate it with times = ", format(inp@horizon), " (it gives no risk at ", paste(format(times), collapse = ", "), ")", call. = FALSE)
    return(matrix(as.double(stats::predict(inp, d, type = "risk")), ncol = 1L))
  }
  if (S7::S7_inherits(inp, PseudoGLMFit)) {
    if (inp@type %in% c("rmst", "rmtl"))
      stop(lab, ": a pseudo-observation model of type \"", inp@type, "\" predicts a restricted mean time, not a probability: assess() evaluates predicted risks. ",
           "Fit type = \"cuminc\" or \"survival\", or use another model", call. = FALSE)
    miss <- times[is.na(match(times, inp@times))]
    if (length(miss))
      stop(lab, ": a pseudo-observation model gives the risk only at the times of its fit (", paste(format(inp@times), collapse = ", "),
           "); evaluate it with times = those times (no risk at ", paste(format(miss), collapse = ", "), ")", call. = FALSE)
    if (inp@type == "cuminc" && !identical(as.integer(inp@cause), as.integer(cause)))
      stop(lab, ": the pseudo-observation model is for cause ", inp@cause, " but cause = ", cause, " is evaluated", call. = FALSE)
    r <- as.matrix(stats::predict(inp, d, times = times, type = "response"))
    if (any(!is.finite(r)) || .sx_reduce("min", as.double(r)) < 0 || .sx_reduce("max", as.double(r)) > 1)
      stop(lab, ": the pseudo-observation model with link \"", inp@link, "\" predicts values outside [0, 1] (range ", format(.sx_reduce("min", as.double(r))),
           " to ", format(.sx_reduce("max", as.double(r))), "), which are not probabilities and are not clipped; refit it with link = \"logit\", \"cloglog\" or \"log\"",
           call. = FALSE)
    return(unname(if (inp@type == "survival") .sx_ew("complement", r) else r))
  }
  NULL
}

# predict = and score = : NULL, one value for every source, or a list named like the sources
.assess_named <- function(v, labs, what, ok) {
  out <- stats::setNames(vector("list", length(labs)), labs)
  if (is.null(v)) return(out)
  if (is.list(v) && !is.null(names(v)) && all(nzchar(names(v)))) {
    bad <- setdiff(names(v), labs)
    if (length(bad)) stop(what, " = has the names ", paste(bad, collapse = ", "), " which are not sources of x (", paste(labs, collapse = ", "), ")", call. = FALSE)
    for (k in names(v)) { if (!ok(v[[k]])) stop(what, " = for '", k, "' has the wrong type", call. = FALSE); out[[k]] <- v[[k]] }
    return(out)
  }
  if (!ok(v)) stop(what, " = must be ", if (what == "predict") "a function(object, newdata, times, cause) returning a matrix of risks" else "a numeric vector (one score per subject) or a function(object, newdata)", ", or a list of them named like the sources", call. = FALSE)
  if (what == "score" && is.numeric(v) && length(labs) > 1L) stop("score = is one vector but there are ", length(labs), " sources: give a list named like the sources", call. = FALSE)
  for (k in labs) out[[k]] <- v
  out
}

# call a user function giving it the arguments it names (object first)
.assess_call <- function(f, obj, newdata, times, cause) {
  fa <- names(formals(f))
  args <- list(newdata = newdata, times = times, cause = cause)
  if (!("..." %in% fa)) args <- args[names(args) %in% fa]
  do.call(f, c(list(obj), args))
}

.assess_outcome <- function(inputs, time, status, data) {
  col <- function(v) if (is.character(v) && length(v) == 1L) { if (is.null(data) || !v %in% names(data)) stop("'", v, "' is not a column of data", call. = FALSE); data[[v]] } else v
  models <- Filter(function(i) S7::S7_inherits(i) && !S7::S7_inherits(i, SurvXRisk), inputs)
  d <- data
  if (!is.null(time) && !is.null(status)) {
    tm <- col(time)
    if (!is.numeric(tm) || any(!is.finite(tm)) || any(tm < 0)) stop("time must be non-negative finite numbers (one per subject)", call. = FALSE)
    if (length(col(status)) != length(tm)) stop("time has ", length(tm), " values but status has ", length(col(status)), call. = FALSE)
    return(list(time = as.double(tm), status = .assess_status(col(status)), data = d))
  }
  if (!is.null(time) || !is.null(status)) stop("give both time and status (or neither, with a fitted model)", call. = FALSE)
  if (!length(models)) stop("give time and status (time = , status = ): risk_input() objects and models of other packages do not carry the outcome that is evaluated against", call. = FALSE)
  m1 <- models[[1L]]
  if (is.null(d)) {
    d <- .cindex_data(m1)
    return(list(time = as.double(m1@time), status = as.integer(m1@status), data = d))
  }
  vars <- intersect(all.vars(stats::formula(m1)), names(d))
  d <- d[stats::complete.cases(d[, vars, drop = FALSE]), , drop = FALSE]
  f <- .sx_frame(stats::formula(m1), d, entry_ok = TRUE, specials_ok = TRUE, frailty_ok = TRUE, offset_ok = TRUE)
  list(time = as.double(f$time), status = as.integer(f$status), data = d)
}

# entry times of the rows of the evaluation data, from the formula of the first model written Event(time, status, entry); NULL
# without delayed entry, or where no model names it
.assess_entry <- function(inputs, d, n) {
  for (m in inputs) {
    if (.assess_is_landmark_model(m) || !S7::S7_inherits(m) || S7::S7_inherits(m, SurvXRisk)) next
    fm <- tryCatch(stats::formula(m), error = function(e) NULL)
    if (!inherits(fm, "formula") || length(fm) != 3L || !is.call(fm[[2L]])) next
    e <- tryCatch(match.call(Event, fm[[2L]])$entry, error = function(e) NULL)
    if (is.null(e)) next
    v <- if (is.null(d)) tryCatch(m@entry, error = function(e) NULL) else tryCatch(eval(e, d, environment(fm)), error = function(e) NULL)
    if (length(v) != n || anyNA(v) || .sx_reduce("max", as.double(v)) <= 0) return(NULL)
    return(as.double(v))
  }
  NULL
}

.assess_risk <- function(inp, d, times, cause, n, lab, pf = NULL, landmark = NULL, keep = NULL, n_all = n, K = 1L) {
  if (S7::S7_inherits(inp, SurvXRisk)) {
    j <- match(times, inp@times)
    if (anyNA(j)) stop(lab, ": no predicted risk at time ", paste(format(times[is.na(j)]), collapse = ", "), "; its times are ", paste(format(inp@times), collapse = ", "), call. = FALSE)
    rk <- inp@risk[, j, drop = FALSE]
    if (!is.null(landmark) && inp@n == n_all && n_all != n) rk <- rk[keep, , drop = FALSE]   # given for every subject: keep those at risk at the landmark
    else if (inp@n != n) stop(lab, ": ", inp@n, " predicted risks but ", n, " subjects in the outcome",
                              if (!is.null(landmark)) paste0(" (the ", n, " still at risk at the landmark ", format(landmark), "; ", n_all, " in the data: give the risks of either set)"), call. = FALSE)
    return(rk)
  }
  if (is.null(d)) stop(lab, ": give data to predict for (data = )", call. = FALSE)
  # a model of this package fitted to the whole follow-up: the risk after the landmark of a subject event-free then
  if (!is.null(landmark) && is.null(pf) && !.assess_is_landmark_model(inp) && S7::S7_inherits(inp) && is.null(.assess_registered(inp))) {
    r <- tryCatch(.sx_window_risk(inp, d, times, cause, landmark, K), error = function(e) stop(lab, ": ", conditionMessage(e), call. = FALSE))
    return(.assess_check(r, n, times, lab))
  }
  if (!is.null(landmark) && is.null(pf) && !.assess_is_landmark_model(inp))
    stop(lab, ": a model of the whole follow-up gives the risk from time 0, not the risk in the window after the landmark ", format(landmark),
         " of subjects still at risk. Give a landmark supermodel (landmark(..., model = ), fitted on stacked landmark data), the conditional risks as risk_input(), ",
         "or predict = function(object, newdata, times, cause) for the window", call. = FALSE)
  reg <- if (is.null(pf)) .assess_registered(inp) else NULL
  r <- if (!is.null(pf)) {
    tryCatch(.assess_call(pf, inp, d, times, cause), error = function(e) stop(lab, ": the function given in predict = failed: ", conditionMessage(e), call. = FALSE))
  } else if (!is.null(reg)) {
    tryCatch(.assess_call(reg$predict, inp, d, times, cause), error = function(e) stop(lab, ": the function registered with assess_register() for class '", class(inp)[1L], "' failed: ", conditionMessage(e), call. = FALSE))
  } else if (S7::S7_inherits(inp)) {
    .assess_special(inp, d, times, cause, lab, landmark) %||% .cv_predict(inp, d, times, cause)
  } else .assess_external(inp, d, times, cause, lab)
  .assess_check(r, n, times, lab)
}

# predicted risks of a model of another package: riskRegression::predictRisk() has methods for coxph, cph, CauseSpecificCox, FGR,
# rfsrc, ranger, glm, penCox and others; any other object needs predict = or risk_input()
.assess_external <- function(inp, d, times, cause, lab) {
  cls <- class(inp)[1L]
  help <- paste0("\n  To evaluate it give its predicted risks yourself, in one of two ways:\n",
                 "  - risk_input(matrix, times = ): a matrix with one row per subject and one column per time, the probability that the event\n",
                 "    (competing risks: the cumulative incidence of the cause) has occurred by that time;\n",
                 "  - predict = function(object, newdata, times, cause) { ... }: a function that returns that matrix from the model\n",
                 "    (for a model with a method of pec::predictSurvProb and one event type: function(object, newdata, times) 1 - pec::predictSurvProb(object, newdata, times)).")
  # riskRegression::predictRisk.gbm rebuilds the training data with gbm::reconstructGBMdata(), whose covariates do not match the original rows
  # for distribution = "coxph" (checked 2026-12-01: the baseline hazard then differs from the Breslow estimate by up to 25%); not used silently
  if (inherits(inp, "gbm"))
    stop(lab, ": a gbm model is not evaluated through riskRegression::predictRisk, whose baseline hazard is built from gbm::reconstructGBMdata() and does not use the training rows as given.", help, call. = FALSE)
  if (!requireNamespace("riskRegression", quietly = TRUE))
    stop(lab, ": a model of class '", cls, "' needs the package riskRegression to extract its predictions, which is not installed.", help, call. = FALSE)
  tryCatch(riskRegression::predictRisk(inp, newdata = d, times = times, cause = cause),
           error = function(e) stop(lab, ": assess() could not get predicted risks from a model of class '", cls, "' (riskRegression::predictRisk said: ",
                                    conditionMessage(e), ").", help, call. = FALSE))
}

# the checks that make a wrong shape or a wrong meaning of the predictions visible, with the remedy
.assess_check <- function(r, n, times, lab) {
  nt <- length(times)
  if (is.data.frame(r)) r <- as.matrix(r)
  if (is.list(r) || !is.numeric(r)) stop(lab, ": the predictions are not a numeric matrix (got ", class(r)[1L], "); they must have one row per subject and one column per time", call. = FALSE)
  if (is.null(dim(r))) { if (nt == 1L) r <- matrix(r, ncol = 1L) else stop(lab, ": the predictions are a vector of ", length(r), " values but there are ", nt, " times; give a matrix with one column per time", call. = FALSE) }
  if (nrow(r) != n || ncol(r) != nt)
    stop(lab, ": the predictions are a ", nrow(r), " x ", ncol(r), " matrix but ", n, " subjects x ", nt, " times (", paste(format(times), collapse = ", "),
         ") are needed: rows are subjects in the order of the data, columns the times", call. = FALSE)
  if (anyNA(r) || any(!is.finite(r))) stop(lab, ": ", sum(!is.finite(r)), " predictions are missing or not finite; remove or impute them (a model may refuse rows with missing covariates)", call. = FALSE)
  if (.sx_reduce("min", as.double(r)) < 0 || .sx_reduce("max", as.double(r)) > 1) stop(lab, ": the predictions are not probabilities (range ", format(.sx_reduce("min", as.double(r))), " to ", format(.sx_reduce("max", as.double(r))), "); give the risk of the event by each time", call. = FALSE)
  note <- NULL
  if (nt > 1L) {
    mu <- vapply(seq_len(nt), function(j) .sx_reduce("mean", r[, j]), 0)
    if (all(.sx_ew("sub", mu[-1L], mu[-nt]) < 0))
      warning(lab, ": the average prediction decreases with time, which a risk (cumulative incidence) cannot do; these look like survival probabilities. ",
              "If so give 1 - survival (risk_input(1 - S, times = ), or predict = function(...) 1 - ...)", call. = FALSE)
  }
  unname(r)
}

.assess_build_table <- function(labs, times, A, chosen, M) {
  nt <- length(times)
  keep <- list(brier = c("brier", "brier_se", "brier_lower", "brier_upper", "brier_null", "ipa"),
               auc = c("auc", "auc_se", "auc_lower", "auc_upper"),
               calibration = c("oe", "oe_lower", "oe_upper", "ici", "e50", "e90", "calib_error"))
  diffs <- list(brier = c("brier_diff", "brier_diff_se", "brier_diff_p"), auc = c("auc_diff", "auc_diff_se", "auc_diff_p"))
  cols <- unlist(keep[intersect(chosen, names(keep))], use.names = FALSE)
  if (M > 1L) cols <- c(cols, unlist(diffs[intersect(chosen, names(diffs))], use.names = FALSE))
  rows <- lapply(seq_len(M), function(m) {
    l <- list(source = rep(labs[m], nt), time = times)
    for (cn in cols) l[[cn]] <- if (is.null(A)) rep(NA_real_, nt) else A$a[cn, , m]
    if (M > 1L && !is.null(A)) l$reference <- ifelse(is.na(A$ref), NA_character_, labs[A$ref])
    .df(l)
  })
  do.call(rbind, rows)
}

.assess_lines <- function(x, detail = FALSE) {
  lv <- .pct(x@level)
  M <- length(x@labels)
  out <- c(paste0("Assessment of predicted risks of cause ", x@cause, ": ", M, " source", if (M > 1L) "s", ", ", x@n, " subjects",
                  if (!is.null(x@landmark)) paste0(" at risk at the landmark ", format(x@landmark), " (times counted from it)")),
           paste0("  Times: ", paste(format(x@times), collapse = ", "), "   subjects with the cause by each time: ", paste(format(x@events), collapse = ", ")),
           paste0("  Measures: ", paste(x@measures, collapse = ", ")),
           if (.assess_uses_weights(x)) paste0("  Censoring weights: ", x@censoring$label), "")
  tb <- x@table
  if ("brier" %in% x@measures) {
    d <- data.frame(source = tb$source, time = format(tb$time), brier = .num(tb$brier, 4L), `null model` = .num(tb$brier_null, 4L),
                    IPA = .num(tb$ipa, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(tb$brier_lower, tb$brier_upper, 4L)
    out <- c(out, "Brier score: LOWER is better (0 = perfect; the null model gives everyone the same risk). IPA = 1 - Brier/null Brier: HIGHER is better (0 = no better than the null model, negative = worse)", .table_lines(d), "")
  }
  if (!is.null(x@integrated)) {
    ib <- x@integrated
    d <- data.frame(source = ib$source, IBS = .num(ib$ibs, 4L), `null model` = .num(ib$ibs_null, 4L), IPA = .num(ib$ipa, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(ib$lower, ib$upper, 4L)
    rg <- attr(ib, "range")
    out <- c(out, paste0("Integrated Brier score over times ", format(rg[1L]), " to ", format(rg[2L]), ": LOWER is better (the average of the Brier score over the times; IPA: HIGHER is better)"),
             .table_lines(d), "")
    if (M > 1L && !is.na(attr(ib, "reference")))
      out <- c(out, paste0("Reference for the integrated differences (lowest IBS): ", attr(ib, "reference")),
               .table_lines(data.frame(source = ib$source, `IBS diff` = .num(ib$diff, 4L), p = .pval(ib$diff_p), check.names = FALSE)), "")
  }
  if ("auc" %in% x@measures) {
    d <- data.frame(source = tb$source, time = format(tb$time), AUC = .num(tb$auc, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(tb$auc_lower, tb$auc_upper, 3L)
    out <- c(out, "Time-dependent AUC: HIGHER is better (1 = perfect ranking, 0.5 = no better than chance)", .table_lines(d), "")
  }
  if ("calibration" %in% x@measures) {
    d <- data.frame(source = tb$source, time = format(tb$time), `O/E` = .num(tb$oe, 3L), ci = .ci_text(tb$oe_lower, tb$oe_upper, 3L),
                    ICI = .num(tb$ici, 4L), E50 = .num(tb$e50, 4L), E90 = .num(tb$e90, 4L), check.names = FALSE)
    names(d)[4L] <- paste0(lv, " CI")
    out <- c(out, "Calibration: O/E (observed/expected) closest to 1 is best (below 1: risks predicted too high; above 1: too low); ICI, E50, E90 (mean, median and 90th percentile of the absolute calibration error): LOWER is better, 0 = perfect",
             .table_lines(d), "")
    if (detail) for (k in x@labels) for (j in seq_along(x@times)) {
      cc <- x@calibration[[k]][[j]]
      out <- c(out, paste0("  ", k, ", time ", format(x@times[j]), ": predicted and observed risk by group"),
               .table_lines(data.frame(group = cc$group, n = cc$n, predicted = .num(cc$predicted, 3L), observed = .num(cc$observed, 3L)), 4L), "")
    }
  }
  if (!is.null(x@slope)) {
    sl <- x@slope
    d <- data.frame(source = sl$source, time = format(sl$time), slope = .num(sl$slope, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(sl$lower, sl$upper, 3L)
    out <- c(out, "Calibration slope: closest to 1 is best (below 1: the predicted risks are too extreme, above 1: too moderate)", .table_lines(d), "")
  }
  if (!is.null(x@validation)) {
    vt <- x@validation$table
    d <- data.frame(source = vt$source, time = format(vt$time), check.names = FALSE)
    col <- function(label, nm, digits) if (!is.null(vt[[nm]])) d[[label]] <<- .num(vt[[nm]], digits)
    col("Brier", "brier", 4L); col("Brier validated", "brier_validated", 4L); col("IPA", "ipa", 3L); col("IPA validated", "ipa_validated", 3L)
    col("AUC", "auc", 3L); col("AUC validated", "auc_validated", 3L)
    col("O/E", "oe", 3L); col("O/E validated", "oe_validated", 3L); col("ICI", "ici", 4L); col("ICI validated", "ici_validated", 4L)
    col("slope", "slope", 3L); col("slope validated", "slope_validated", 3L); col("D", "d", 3L); col("D validated", "d_validated", 3L)
    col("R2_D", "r2_d", 3L); col("R2_D validated", "r2_d_validated", 3L); col("C", "cindex", 3L); col("C validated", "cindex_validated", 3L)
    out <- c(out, paste0("Validation by refitting (", x@validation$info, "). A validated value that is worse than the apparent one shows how much the apparent value was too optimistic."),
             .table_lines(d), "")
    th <- x@validation$threshold
    if (!is.null(th)) {
      dt <- data.frame(source = th$source, time = format(th$time), cutoff = format(th$cutoff), check.names = FALSE)
      for (v in c("sensitivity", "specificity", "ppv", "npv")) dt[[toupper(substr(v, 1L, 4L))]] <- paste0(.num(th[[v]], 3L), " (validated ", .num(th[[paste0(v, "_validated")]], 3L), ")")
      out <- c(out, "Validated sensitivity, specificity and predictive values at the cutoffs: as.data.frame(x, what = \"validation_threshold\")", .table_lines(dt), "")
    }
  }
  if (!is.null(x@roc)) out <- c(out, paste0("ROC curve at time ", format(attr(x@roc, "time")), " computed for ", paste(x@labels, collapse = ", "), ": plot(fit, what = \"roc\") (the area is the AUC above)"), "")
  if (M > 1L && any(c("brier", "auc") %in% x@measures)) {
    d <- data.frame(time = format(tb$time[tb$source == x@labels[1L]]), reference = tb$reference[tb$source == x@labels[1L]], check.names = FALSE)
    out <- c(out, paste0("Reference for the differences (", .sx_by_text[[if (length(x@by)) x@by else "brier"]], "): ", paste(paste0("t = ", format(d$time), ": ", d$reference), collapse = "; ")))
    if ("brier" %in% x@measures) {
      dd <- data.frame(source = tb$source, time = format(tb$time), `Brier diff` = .num(tb$brier_diff, 4L), p = .pval(tb$brier_diff_p), check.names = FALSE)
      out <- c(out, "Brier score minus the reference: positive = worse than the reference, negative = better; p tests the difference", .table_lines(dd), "")
    }
    if ("auc" %in% x@measures) {
      dd <- data.frame(source = tb$source, time = format(tb$time), `AUC diff` = .num(tb$auc_diff, 4L), p = .pval(tb$auc_diff_p), check.names = FALSE)
      out <- c(out, "AUC minus that of the reference: negative = worse than the reference; p tests the difference", .table_lines(dd), "")
    }
    out <- c(out, "Every pair of sources, with p-values adjusted for the number of pairs (Holm): as.data.frame(x, what = \"differences\")", "")
  }
  if (!is.null(x@decision)) {
    th <- unique(x@decision$table$threshold)
    out <- c(out, paste0("Decision curve at time ", format(x@decision$t), ": net benefit, HIGHER is better; a source helps at the thresholds where its curve is above both treating everyone and treating no one (net benefit 0). See plot(), as.data.frame(x, what = \"decision\")"), "")
  }
  if (!is.null(x@concordance)) {
    cc <- x@concordance
    d <- data.frame(source = cc$source, C = .num(cc$concordance, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(cc$lower, cc$upper, 3L)
    ci_i <- x@cindex_info
    kind <- if (!is.null(ci_i) && ci_i$method == "uno") paste0("Uno's C (censoring-weighted), pairs with the first time up to tau = ", format(ci_i$tau)) else "Harrell's C"
    if (!is.null(ci_i) && identical(ci_i$tied_censoring, "exclude")) kind <- paste0(kind, ", controls censored at the case's time left out")
    out <- c(out, paste0("Concordance index, ", kind, " (ranking over the whole follow-up): HIGHER is better (1 = perfect, 0.5 = no better than chance)"), .table_lines(d), "")
  }
  if (!is.null(x@threshold)) {
    th <- x@threshold
    d <- data.frame(source = th$source, time = format(th$time), cutoff = format(th$cutoff), check.names = FALSE)
    for (v in c("sensitivity", "specificity", "ppv", "npv")) d[[toupper(substr(v, 1L, 4L))]] <- paste0(.num(th[[v]], 3L), " (", .num(th[[paste0(v, "_lower")]], 3L), " to ", .num(th[[paste0(v, "_upper")]], 3L), ")")
    out <- c(out, "Sensitivity (share of cases called positive), specificity (share of non-cases called negative), PPV (share of those called positive who are cases) and NPV (share of those called negative who are not) of the predicted risk at the cutoffs (positive: predicted risk >= cutoff), with bootstrap intervals", .table_lines(d), "")
  }
  if (!is.null(x@dstat)) {
    ds <- x@dstat
    d <- data.frame(source = ds$source, D = .num(ds$D, 3L), check.names = FALSE)
    d[[paste0(lv, " CI")]] <- .ci_text(ds$lower, ds$upper, 3L)
    d[["R2_D"]] <- .num(ds$r2, 3L)
    d[[paste0("R2_D ", lv, " CI")]] <- .ci_text(ds$r2_lower, ds$r2_upper, 3L)
    out <- c(out, "Royston-Sauerbrei D (separation of the prognostic index) and R2_D (explained variation): HIGHER is better (D = 0: no separation)", .table_lines(d), "")
  }
  if (nrow(x@skipped)) out <- c(out, "Measures not computed:", paste0("  - ", x@skipped$measure, ": ", x@skipped$reason), "")
  if (length(x@notes)) out <- c(out, "Notes:", paste0("  - ", x@notes), "")
  c(out, if (.assess_uses_weights(x) && grepl("marginal", x@censoring$label))
           "The Brier score, the AUC and the ROC curve weight by the inverse probability of censoring (Kaplan-Meier); this assumes that censoring does not depend on covariates (censoring = gives other weights).",
    "", .method_lines(.method_keys(x)))
}

# the censoring weights are part of the Brier score, the AUC and the ROC curve only
.assess_uses_weights <- function(x) !is.null(x@censoring) && any(c("brier", "ibs", "auc", "roc") %in% x@measures)

S7::method(print, RiskAssessment) <- function(x, ...) { cat(.assess_lines(x, FALSE), sep = "\n"); invisible(x) }
S7::method(summary, RiskAssessment) <- function(object, ...) { cat(.assess_lines(object, TRUE), sep = "\n"); invisible(object) }
S7::method(as.data.frame, RiskAssessment) <- function(x, row.names = NULL, optional = FALSE, what = c("table", "calibration", "decision", "concordance", "integrated", "roc", "slope", "d", "threshold", "validation", "validation_threshold", "differences"), ...) {
  # without what =, the block that holds the numbers when the table has none (only measures outside the table were asked for)
  if (missing(what) && ncol(x@table) <= 2L) {
    have <- c("integrated", "concordance", "decision", "roc")[c(!is.null(x@integrated), !is.null(x@concordance), !is.null(x@decision), !is.null(x@roc))]
    what <- if (length(have)) have[1L] else "table"
  } else what <- match.arg(what)
  if (what == "differences") {
    p <- x@pairs_data
    out <- if (!is.null(p)) .sx_pair_diffs(x@labels, p$time, p$status, x@times, x@cause, x@risks, x@measures, p$W, p$wt, p$cl, p$cens)
    if (is.null(out)) stop("there are no differences: give two or more sources and measures = \"brier\", \"auc\" or \"ibs\"", call. = FALSE)
    return(out)
  }
  switch(what,
         table = x@table,
         calibration = { if (is.null(x@calibration)) stop("calibration was not computed", call. = FALSE)
           parts <- list()
           for (k in names(x@calibration)) for (j in seq_along(x@times)) {
             cc <- x@calibration[[k]][[j]]
             parts[[length(parts) + 1L]] <- data.frame(source = k, time = x@times[j], group = cc$group, n = cc$n,
                                                       predicted = cc$predicted, observed = cc$observed)
           }
           do.call(rbind, parts) },
         decision = { if (is.null(x@decision)) stop("the decision curve was not computed (it needs one time)", call. = FALSE); x@decision$table },
         roc = { if (is.null(x@roc)) stop("the ROC curve was not computed (measures = \"roc\", one time)", call. = FALSE)
           do.call(rbind, lapply(names(x@roc), function(k) if (is.null(x@roc[[k]])) NULL else data.frame(source = k, time = attr(x@roc, "time"), x@roc[[k]]))) },
         validation = { if (is.null(x@validation)) stop("no validation was made (fit = and validation = \"cv\" or \"bootstrap\")", call. = FALSE); x@validation$table },
         validation_threshold = { if (is.null(x@validation$threshold)) stop("no validated values at cutoffs (measures = \"threshold\", cutoffs = , with validation = )", call. = FALSE); x@validation$threshold },
         slope = { if (is.null(x@slope)) stop("the calibration slope was not computed (measures = \"slope\")", call. = FALSE); x@slope },
         d = { if (is.null(x@dstat)) stop("D and R2_D were not computed (measures = \"d\")", call. = FALSE); x@dstat },
         threshold = { if (is.null(x@threshold)) stop("the values at the cutoffs were not computed (measures = \"threshold\", cutoffs = )", call. = FALSE); x@threshold },
         integrated = { if (is.null(x@integrated)) stop("the integrated Brier score was not computed (measures = \"ibs\", two or more times)", call. = FALSE); x@integrated },
         concordance = { if (is.null(x@concordance)) stop("the concordance index was not computed (measures = \"cindex\")", call. = FALSE); x@concordance })
}

S7::method(plot, RiskAssessment) <- function(x, what = c("calibration", "brier", "auc", "roc", "risk", "decision"), time = NULL, legend = TRUE,
                                              reference = TRUE, interval = TRUE, band = TRUE, col = NULL, lwd = 2,
                                              title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  if (missing(what)) {
    # the first figure that the computed measures allow; the distribution of the predicted risks is always there
    have <- c(calibration = !is.null(x@calibration), brier = "brier" %in% x@measures, auc = "auc" %in% x@measures,
              roc = !is.null(x@roc), decision = !is.null(x@decision), risk = TRUE)
    what <- names(have)[have][1L]
  } else what <- match.arg(what)
  if (what == "decision") {
    if (is.null(x@decision)) stop("the decision curve was not computed (it needs one time): use measures = \"decision\"", call. = FALSE)
    return(plot(x@decision, legend = legend, reference = reference, col = col, lwd = lwd, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab,
                caption = caption, ...))
  }
  colv <- if (is.null(col)) c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9") else col
  cl <- function(k) colv[(k - 1L) %% length(colv) + 1L]
  M <- length(x@labels)
  jt <- function() {
    j <- if (is.null(time)) length(x@times) else match(time, x@times)
    if (is.na(j)) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
    j
  }
  # texts (rule 15): default text, a string, or NULL for none; the note "How to read" is the default caption; the legend is below the panel
  how <- function(w, j = NULL) switch(w,
    calibration = paste0("How to read: points (risk groups) and lines (smooth curve) on the dashed diagonal mean the predicted risks match the observed ones; above it the risk is under-predicted, below it over-predicted. ",
                         if (any(vapply(x@calibration, function(l) !is.null(attr(l[[j]], "band")), NA))) "The shaded band is the pointwise bootstrap interval of the smooth curve." else "No confidence band is drawn (calibration_band = 200 adds one)."),
    brier = "How to read: lower is better; the dashed line is the model without covariates, a source above it predicts worse than no model. Vertical bars are the confidence intervals at each time.",
    auc = "How to read: higher is better; the dashed line at 0.5 is no better than chance. Vertical bars are the confidence intervals at each time.",
    roc = "How to read: the closer a curve is to the top-left corner the better; the diagonal is chance. Cases are those with the event of interest by this time, controls everyone else (competing events included), with censoring weights.",
    risk = "How to read: boxes show the middle half of the predicted risks of each source. Narrow boxes close together mean the model hardly separates subjects; a wide spread with good calibration and a high AUC is what a useful model shows.")
  lbl <- NULL; leg_lab <- if (isTRUE(legend) && M > 1L && what != "risk") x@labels else NULL
  open_fig <- function(title0, sub0, xlab0, ylab0, cap0, leg_at = "bottom") {
    lbl <<- .sx_text_set(list(title = title0, sub = sub0, xlab = xlab0, ylab = ylab0), title, subtitle, xlab, ylab, caption, cap0 = cap0)
    op <- .sx_base_margins(lbl, leg_lab, 0.85, top = 1.2)
    op
  }
  lab_ <- function(z) if (is.null(z)) "" else z
  leg <- function(pos) { if (!is.null(leg_lab)) .sx_legend_below(leg_lab, col = vapply(seq_len(M), cl, character(1)), pch = 19, lty = 1, lwd = lwd, cex = 0.85); .sx_decorate(lbl, leg_lab, 0.85) }
  tb <- x@table
  if (what == "calibration") {
    if (is.null(x@calibration)) stop("calibration was not computed: use measures = \"calibration\"", call. = FALSE)
    j <- jt()
    all_p <- unlist(lapply(x@calibration, function(l) c(l[[j]]$predicted, l[[j]]$observed)))
    lim <- c(0, max(all_p, na.rm = TRUE))
    op <- open_fig(paste0("Calibration at time ", format(x@times[j])), NULL, "predicted risk", "observed risk", how("calibration", j)); on.exit(graphics::par(op))
    .sx_canvas(list(...), NA, xlim = lim, ylim = lim, xlab = lab_(lbl$xlab), ylab = lab_(lbl$ylab))
    if (reference) graphics::abline(0, 1, lty = 2, col = "grey50")
    for (k in seq_len(M)) {
      cc <- x@calibration[[k]][[j]]
      sm <- attr(cc, "smooth")
      bd <- attr(cc, "band")
      if (band && !is.null(bd)) graphics::polygon(c(bd$predicted, rev(bd$predicted)), c(bd$lower, rev(bd$upper)), col = grDevices::adjustcolor(cl(k), 0.18), border = NA)
      if (!is.null(sm)) graphics::lines(sm$predicted, sm$observed, col = cl(k), lwd = lwd)
      graphics::points(cc$predicted, cc$observed, col = cl(k), pch = 19)
    }
    leg("topleft")
  } else if (what %in% c("brier", "auc")) {
    if (what == "brier" && !("brier" %in% x@measures)) stop("the Brier score was not computed: use measures = \"brier\"", call. = FALSE)
    if (what == "auc" && !("auc" %in% x@measures)) stop("the AUC was not computed: use measures = \"auc\"", call. = FALSE)
    y <- tb[[what]]; lo <- tb[[paste0(what, "_lower")]]; hi <- tb[[paste0(what, "_upper")]]
    rng <- range(c(y, lo, hi, if (what == "brier") tb$brier_null), na.rm = TRUE)
    op <- open_fig(if (what == "brier") "Brier score over time" else "Time-dependent AUC over time", NULL, "time", if (what == "brier") "Brier score" else "time-dependent AUC", how(what)); on.exit(graphics::par(op))
    .sx_canvas(list(...), NA, xlim = range(x@times), ylim = rng, xlab = lab_(lbl$xlab), ylab = lab_(lbl$ylab))
    for (k in seq_len(M)) {
      i <- tb$source == x@labels[k]
      if (interval) graphics::segments(tb$time[i], lo[i], tb$time[i], hi[i], col = cl(k))
      graphics::lines(tb$time[i], y[i], col = cl(k), type = "o", pch = 19, lwd = lwd)
    }
    if (reference) { if (what == "brier") { i <- tb$source == x@labels[1L]; graphics::lines(tb$time[i], tb$brier_null[i], lty = 2, col = "grey50") }
                     else graphics::abline(h = 0.5, lty = 2, col = "grey50") }
    leg(NULL)
  } else if (what == "roc") {
    if (is.null(x@roc)) stop("the ROC curve was not computed (measures = \"roc\", one time)", call. = FALSE)
    op <- open_fig(paste0("ROC curve at time ", format(attr(x@roc, "time"))), NULL, "1 - specificity", "sensitivity", how("roc")); on.exit(graphics::par(op))
    .sx_canvas(list(...), NA, xlim = c(0, 1), ylim = c(0, 1), xlab = lab_(lbl$xlab), ylab = lab_(lbl$ylab), asp = 1)
    if (reference) graphics::abline(0, 1, lty = 2, col = "grey50")
    for (k in seq_len(M)) { r <- x@roc[[k]]; if (!is.null(r)) graphics::lines(.sx_ew("complement", r$specificity), r$sensitivity, col = cl(k), lwd = lwd, type = "s") }
    leg(NULL)
  } else {
    if (is.null(x@risks)) stop("the predicted risks were not stored", call. = FALSE)
    j <- jt()
    rk <- lapply(x@risks, function(r) r[, j])
    op <- open_fig("Distribution of the predicted risks", NULL, paste0("predicted risk at time ", format(x@times[j])), NULL, how("risk")); on.exit(graphics::par(op))
    graphics::boxplot(rk, horizontal = TRUE, col = vapply(seq_len(M), cl, character(1)), las = 1, xlab = lab_(lbl$xlab), ylab = lab_(lbl$ylab), ...)
    leg(NULL)
  }
  invisible(x)
}

# status: 0 = censored, 1..K = causes; a factor (first level = censored, as Event()), a logical or a 0/1/2 numeric vector
.assess_status <- function(st) {
  if (is.factor(st)) { message("status is a factor: its first level ('", levels(st)[1L], "') is taken as censored, the others are the causes 1, 2, ... in the order of the levels"); return(as.integer(st) - 1L) }
  if (is.logical(st)) return(as.integer(st))
  if (is.character(st)) stop("status is a character vector: use 0 = censored, 1, 2, ... = the causes, or a factor whose first level means censored", call. = FALSE)
  if (!is.numeric(st) || anyNA(st) || any(st < 0) || any(st != round(st))) stop("status must be whole numbers: 0 = censored, 1, 2, ... = the causes (no missing values)", call. = FALSE)
  as.integer(st)
}

# the time-free score of a source for the concordance index: supplied (score =), the linear predictor of a Cox, Fine-Gray or
# cause-specific Cox model of this package, or of a coxph / cph object; NULL when there is none
.assess_score <- function(inp, sf, d, cause, n) {
  chk <- function(v, how) {
    v <- as.double(v)
    if (length(v) != n) stop("the score (", how, ") has ", length(v), " values but there are ", n, " subjects", call. = FALSE)
    if (any(!is.finite(v))) stop("the score (", how, ") has missing or non-finite values", call. = FALSE)
    list(score = v, how = how)
  }
  if (!is.null(sf)) {
    v <- if (is.function(sf)) .assess_call(sf, inp, d, NULL, cause) else sf
    return(chk(v, "the score supplied in score ="))
  }
  if (S7::S7_inherits(inp, SurvXRisk) || is.null(d)) return(list(score = NULL))
  reg <- .assess_registered(inp)
  if (!is.null(reg) && is.function(reg$score)) {
    v <- tryCatch(.assess_call(reg$score, inp, d, NULL, cause), error = function(e) stop("the score registered with assess_register() for class '", class(inp)[1L], "' failed: ", conditionMessage(e), call. = FALSE))
    return(chk(v, "the score registered with assess_register()"))
  }
  # csc(): the linear predictor of the cause-specific hazard model of the cause (the models of a CSCFit are lists, not CoxFit objects)
  if (S7::S7_inherits(inp, CSCFit) && !.assess_is_landmark_model(inp) && cause <= inp@K) {
    lp <- tryCatch(as.double(.sx_linpred(.sx_newX(inp, d), inp@models[[cause]]$coefficients,
                                         if (.csc_has_offset(inp)) .csc_offset(inp, cause, d))), error = function(e) NULL)
    if (is.null(lp) || length(lp) != n || any(!is.finite(lp))) return(list(score = NULL))
    return(list(score = lp, how = paste0("the linear predictor of the cause-specific hazard model of cause ", cause,
                                         " (it ranks the cause-specific hazard, which need not order the cumulative incidences)")))
  }
  lp <- tryCatch({
    if (S7::S7_inherits(inp, CoxFit) && is.null(inp@tt)) as.double(stats::predict(inp, newdata = d, type = "lp"))
    else if (S7::S7_inherits(inp, FineGrayFit)) as.double(.sx_linpred(.sx_newX(inp, d), inp@coefficients, .sx_newoffset(inp, d)))
    else if (!S7::S7_inherits(inp) && inherits(inp, c("coxph", "cph"))) as.double(stats::predict(inp, newdata = d, type = "lp"))
    else NULL
  }, error = function(e) NULL)
  if (is.null(lp) || length(lp) != n || any(!is.finite(lp))) return(list(score = NULL))
  list(score = lp, how = "the linear predictor of the model")
}

# ------------------------------------------------------------------------------------------------
# case weights and clusters (docs/ASSESS_WEIGHTS_CLUSTER.md)
# ------------------------------------------------------------------------------------------------
# a vector of one value per subject, or the name of a column of data
.assess_vec <- function(x, data, n, what, fn) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1L) {
    if (is.null(data) || !x %in% names(data))
      stop(fn, "(): ", what, " = '", x, "' is not a column of data", if (is.null(data)) " (no data was given)" else "", call. = FALSE)
    x <- data[[x]]
  }
  if (length(x) != n)
    stop(fn, "(): ", what, " has ", length(x), " values but ", n, " subjects are evaluated; give one value per subject, or the name of a column of data",
         " (when subjects with missing values in the model are left out, use a column name)", call. = FALSE)
  x
}
# list(w = case weights or NULL, cl = cluster codes 0, 1, ... or NULL)
.assess_design <- function(weights, cluster, data, n, fn = "assess") {
  w <- .assess_vec(weights, data, n, "weights", fn)
  if (!is.null(w)) {
    if (!is.numeric(w) || anyNA(w) || any(!is.finite(w)) || any(w < 0)) stop(fn, "(): weights must be finite, non-negative numbers without missing values", call. = FALSE)
    if (!any(w > 0)) stop(fn, "(): every weight is zero", call. = FALSE)
    w <- as.double(w)
  }
  cl <- .assess_vec(cluster, data, n, "cluster", fn)
  if (!is.null(cl)) {
    if (anyNA(cl)) stop(fn, "(): cluster must not have missing values", call. = FALSE)
    cl <- as.integer(factor(cl)) - 1L
    if (max(cl) < 1L) stop(fn, "(): at least two clusters are needed for a standard error", call. = FALSE)
  }
  list(w = w, cl = cl)
}
.assess_design_sub <- function(des, keep, fn = "assess") {
  if (!is.null(des$w)) { des$w <- des$w[keep]; if (!any(des$w > 0)) stop(fn, "(): every weight is zero in the evaluated subjects", call. = FALSE) }
  if (!is.null(des$cl)) {
    des$cl <- as.integer(factor(des$cl[keep])) - 1L
    if (max(des$cl) < 1L) stop(fn, "(): fewer than two clusters remain in the evaluated subjects", call. = FALSE)
  }
  des
}
.assess_design_notes <- function(des) {
  nt <- character(0)
  if (!is.null(des$w))
    nt <- c(nt, paste0("case weights: every measure is the one of the data set in which subject i is repeated weight i times (exact for whole-number weights): counts become sums of weights, ",
                       "also in the Kaplan-Meier estimate of the censoring distribution and the Aalen-Johansen estimate; the standard errors treat the weights as part of each subject's data ",
                       "(an extension of the cited estimators, validated against repeated rows). The grouped calibration table forms the risk groups of about equal total weight (a subject goes to the group of the midpoint of its cumulative weight) and weights the quantities within them; ",
                       "the Cox calibration model uses Efron ties as survival::coxph(weights = ) does (the Fine-Gray calibration model uses Breslow ties, with and without weights). Weights that are very unequal make the estimates unstable: the effective sample size is ",
                       format(round(sum(des$w)^2 / sum(des$w^2), 1)), " of ", length(des$w), " subjects"))
  if (!is.null(des$cl)) {
    G <- max(des$cl) + 1L
    nt <- c(nt, paste0("clusters: ", G, " clusters; standard errors, intervals and p-values use influence functions summed within clusters (Liang and Zeger 1986; Lin and Wei 1989)",
                       if (G < 20L) paste0("; with fewer than 20 clusters these standard errors are too small (anti-conservative) and the intervals too narrow") else ""))
  }
  nt
}

# ------------------------------------------------------------------------------------------------
# inverse probability of censoring weights
# ------------------------------------------------------------------------------------------------
# list(W = n x nt matrix or NULL (marginal Kaplan-Meier in the core), info, notes)
.assess_weights <- function(censoring, time, status, d, times, cause, n, check, cwt = NULL) {
  nt <- length(times)
  info <- list(label = "Kaplan-Meier estimate of the censoring distribution (marginal)", max_weight = NA_real_, check = NULL)
  notes <- character(0)
  W <- NULL
  cens <- list(type = 1L)                                  # supplied weights: NULL (taken as known)
  if (is.list(censoring) && !is.data.frame(censoring) && !length(censoring))
    stop("censoring = list() holds nothing; use \"km\", a one-sided formula, weights or a model", call. = FALSE)
  if (is.null(censoring) || identical(censoring, "km")) {
    if (isTRUE(check) && !is.null(d)) {
      ck <- .assess_censoring_check(d, time, status)
      info$check <- ck
      if (!is.null(ck$message)) notes <- c(notes, ck$message)
    }
  } else if (inherits(censoring, "formula") || is.function(censoring) || is.matrix(censoring) || is.data.frame(censoring) || is.list(censoring)) {
    if (inherits(censoring, "formula")) {
      if (length(censoring) != 2L) stop("censoring = formula must be one-sided, for example ~ age + sex or ~ strata(centre)", call. = FALSE)
      if (is.null(d)) stop("censoring = ", deparse(censoring), " needs data = (the columns of the formula)", call. = FALSE)
      labs <- attr(stats::terms(censoring), "term.labels")
      is_st <- grepl("^strata[(].*[)]$", labs)
      strata <- NULL; X <- NULL
      if (any(is_st)) {
        gs <- lapply(sub("^strata[(](.*)[)]$", "\\1", labs[is_st]), function(v) tryCatch(eval(str2lang(v), d, environment(censoring)),
                     error = function(e) stop("censoring = ", deparse(censoring), ": ", conditionMessage(e), call. = FALSE)))
        g <- if (length(gs) == 1L) gs[[1L]] else interaction(gs, drop = TRUE)
        if (anyNA(g) || length(g) != n) stop("censoring: the strata variable has missing values or the wrong length", call. = FALSE)
        strata <- as.integer(droplevels(as.factor(g))) - 1L
      }
      if (any(!is_st)) {
        mm <- tryCatch(stats::model.matrix(stats::reformulate(labs[!is_st]), d), error = function(e) stop("censoring = ", deparse(censoring), ": ", conditionMessage(e), call. = FALSE))
        if (nrow(mm) != n) stop("censoring: the covariates of the censoring model have missing values (", n - nrow(mm), " subjects); the censoring model needs complete data", call. = FALSE)
        X <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
        if (ncol(X) == 0L) X <- NULL
      }
      type <- if (!is.null(X)) 2L else if (!is.null(strata)) 1L else 0L
      if (!is.null(X)) {
        qr_rank <- qr(X)$rank
        if (qr_rank < ncol(X)) stop("censoring = ", deparse(censoring), ": the covariates of the censoring model are collinear (rank ", qr_rank, " of ", ncol(X), " columns); remove one", call. = FALSE)
      }
      r <- .C("SX_ipcw_weights", as.integer(n), as.double(time), as.integer(status), as.integer(type), as.integer(if (is.null(X)) 0L else ncol(X)),
              if (is.null(X)) double(1) else .rm(X), as.integer(!is.null(strata)), if (is.null(strata)) integer(1) else as.integer(strata),
              as.integer(nt), as.double(times), W = double(n * nt), gown = double(n), as.integer(!is.null(cwt)), if (is.null(cwt)) double(1) else as.double(cwt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      if (r$rc == -5L) stop("censoring = ", deparse(censoring), ": the Cox model for the censoring time did not converge (too few censored subjects for the number of covariates, or separation); use fewer covariates or ~ strata()", call. = FALSE)
      if (r$rc == -7L) stop("censoring = ", deparse(censoring), ": the estimated probability of remaining uncensored is zero for some subject, so its weight is infinite; the covariates predict censoring too well (a positivity problem)", call. = FALSE)
      .sx_rc(r$rc, "inverse probability of censoring weights")
      W <- matrix(r$W, n, nt)
      info$label <- switch(type + 1L, "Kaplan-Meier estimate of the censoring distribution (marginal)",
                           paste0("Kaplan-Meier estimate of the censoring distribution within strata (", deparse(censoring), ")"),
                           paste0("Cox model for the censoring time: ", deparse(censoring)))
      if (type == 0L) W <- NULL
      cens <- list(type = type + 1L, X = X, strata = strata)       # codes of the core: 1 marginal Kaplan-Meier, 2 stratified, 3 Cox
    } else {
      w <- if (is.function(censoring)) tryCatch(censoring(data = d, times = times, time = time, status = status),
                                                error = function(e) stop("censoring: the function failed: ", conditionMessage(e), call. = FALSE)) else censoring
      if (is.list(w) && !is.data.frame(w)) w <- w[[1L]]
      w <- as.matrix(w)
      if (!is.numeric(w) || nrow(w) != n || ncol(w) != nt)
        stop("censoring: the weights must be a numeric matrix with ", n, " rows (subjects) and ", nt, " columns (times ", paste(format(times), collapse = ", "), "); got ",
             nrow(w), " x ", ncol(w), call. = FALSE)
      if (any(!is.finite(w)) || any(w < 0)) stop("censoring: the weights must be finite and not negative (0 for a subject censored before the time)", call. = FALSE)
      W <- unname(w)
      info$label <- "weights supplied by the user (censoring model of the user)"
      cens <- NULL
      notes <- c(notes, "the weights of the censoring model were supplied: they are used as given and assumed to be 1/G(T-) for subjects with an event by the time, 1/G(t) for those at risk after it and 0 for those censored before it")
    }
  } else stop("censoring must be NULL, \"km\", a one-sided formula (~ x1 + x2, ~ strata(g)), a matrix of weights or a function(data, times, time, status)", call. = FALSE)
  if (!is.null(W)) {
    mx <- vapply(seq_len(nt), function(j) .sx_reduce("max", W[, j]), 0)
    info$max_weight <- mx
    if (any(mx > 20)) notes <- c(notes, paste0("some censoring weights are very large (largest ", format(round(.sx_reduce("max", mx), 1)),
                                                " at time ", format(times[which.max(mx)]), "): the probability of remaining uncensored is small there, so the Brier score and AUC at that time rest on few subjects and are unstable"))
  }
  list(W = W, info = info, notes = notes, cens = cens)
}

# does censoring depend on the columns of data? Cox model of the censoring time on every numeric, logical or factor column
# (except those that are the outcome); likelihood-ratio test
.assess_censoring_check <- function(d, time, status) {
  if (!is.data.frame(d) || ncol(d) == 0L || sum(status == 0L) < 20L) return(list(tested = FALSE))
  cols <- names(d)[vapply(d, function(v) (is.numeric(v) || is.logical(v) || is.factor(v)) && !anyNA(v) && length(unique(v)) > 1L, logical(1))]
  cols <- cols[!vapply(cols, function(cn) { v <- d[[cn]]; is.numeric(v) && length(v) == length(time) && (isTRUE(all.equal(as.double(v), as.double(time))) || isTRUE(all.equal(as.double(v), as.double(status)))) }, logical(1))]
  cols <- utils::head(cols, 30L)
  if (!length(cols)) return(list(tested = FALSE))
  dd <- d[, cols, drop = FALSE]; dd$.sx_ct <- time; dd$.sx_cs <- as.integer(status == 0L)
  f <- stats::reformulate(paste0("`", cols, "`"), response = quote(Event(.sx_ct, .sx_cs)))
  fit <- tryCatch(suppressWarnings(cox(f, data = dd)), error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit@converged)) return(list(tested = FALSE))
  stat <- .sx_ew("mul", .sx_ew("sub", fit@loglik, fit@loglik_null), 2)
  p <- .sx_pchisq_upper(stat, length(fit@coefficients))
  est <- estimates(fit)
  worst <- est[which.min(est$p), ]
  msg <- NULL
  if (is.finite(p) && p < 0.01)
    msg <- paste0("censoring depends on the covariates (likelihood-ratio test of a Cox model for the censoring time on ", length(cols), " column",
                  if (length(cols) > 1L) "s", " of data: p = ", .pval(p), "; strongest: ", worst$term, ", p = ", .pval(worst$p), "). The Kaplan-Meier censoring weights ",
                  "assume that it does not, so the Brier score and AUC may be biased: give censoring = ~ ", paste(utils::head(cols, 5L), collapse = " + "),
                  if (length(cols) > 5L) " + ...", " (a Cox model for the censoring) or your own weights")
  list(tested = TRUE, p = p, df = length(fit@coefficients), message = msg)
}
