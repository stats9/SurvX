# ROC analysis (ADR-018; docs/R8C_ROC_DESIGN.md). The curves, areas, variances and cut-offs are computed in the core
# (survcore/roc.hpp); this file prepares the data and builds, prints and plots the result. (Collated after zzc-assess.R.)

#' ROC curves of risk predictions and markers, for survival, competing risks and binary outcomes
#'
#' Time-dependent ROC curves, the area under them (AUC) with confidence intervals and paired comparisons, predictive
#' values and cut-offs, for one or several predictors: fitted models of this package, \code{\link{risk_input}} objects
#' or numeric markers (larger values meaning higher risk). For a time \eqn{t} the cases are the subjects with the event
#' of interest by \eqn{t} and the controls are the other subjects at \eqn{t} (cumulative cases, dynamic controls;
#' Heagerty, Lumley and Pepe 2000; Blanche, Dartigues and Jacqmin-Gadda 2013). With \code{definition = "incident"} the
#' cases are the subjects with the event at \eqn{t} and the controls those still event-free beyond \eqn{t} (Heagerty and
#' Zheng 2005), which describes how well the marker separates, among the subjects at risk, those who fail now from those
#' who do not; AUC\eqn{(t)} over the event times and its weighted mean, a concordance index, are returned as well. With
#' \code{definition = "static"} the cases are those with the event at \eqn{t} and the controls, the same for every
#' \eqn{t}, those event-free at a fixed time \code{tau} (Cai et al. 2003), so that changes of AUC\eqn{(t)} come from the
#' cases only. With \code{outcome} the classical ROC
#' curve of a binary outcome is computed (DeLong, DeLong and Clarke-Pearson 1988); \code{\link{assess}(p, outcome = )} adds the
#' Brier score, calibration and the decision curve of predicted probabilities.
#'
#' \strong{Use it when} the question is how well a marker or a predicted risk separates subjects with and without the
#' event by a time (or a binary outcome), at which threshold, and whether one predictor separates better than another;
#' \code{definition = "incident"} when the question is how that ability changes over follow-up time;
#' \code{definition = "static"} when the question is how early before the event the marker separates future cases from
#' subjects who remain event-free for a long time.
#'
#' \strong{Use something else when} calibration, the Brier score, the concordance index or decision curves are wanted
#' (\code{\link{assess}}), or the net benefit of a threshold (\code{\link{decision_curve}}).
#'
#' @param x a fitted model, a \code{\link{risk_input}} object, a numeric marker (larger = higher risk), names of columns
#'   of \code{data}, or a named list of these (the predictors are then compared, paired on the same subjects).
#' @param time,status follow-up time and event indicator (0 = censored, 1, 2, ... = the causes), as vectors or column
#'   names of \code{data}; taken from a fitted model when omitted.
#' @param data data frame with the outcome, the markers and the covariates of the models.
#' @param outcome binary outcome instead of \code{time} and \code{status}: 0/1, logical or a factor with two levels
#'   (the second level is the case), as a vector or a column name of \code{data}.
#' @param times times \eqn{t} at which the curves are computed; the default is the quartiles of the times of the events
#'   of interest, or the times of the \code{risk_input} objects.
#' @param cause event type of interest (default 1).
#' @param definition \code{"cumulative"} (cases: event by \eqn{t}; the default), \code{"incident"} (cases: event at
#'   \eqn{t}; controls: event-free beyond \eqn{t}) or \code{"static"} (cases: event at \eqn{t}; controls: event-free
#'   beyond \code{tau}, one event type only).
#' @param estimator for \code{definition = "cumulative"}: \code{"ipcw"} (default; inverse probability of censoring
#'   weighting, Blanche et al. 2013), \code{"km"} (Kaplan-Meier and Bayes' theorem) or \code{"nne"} (nearest neighbour),
#'   both of Heagerty et al. (2000); \code{"recursive"} (Chambless and Diao 2006, a Kaplan-Meier type recursion),
#'   \code{"cox"} (the same authors: from the survival probabilities of a Cox model of the predictor) and
#'   \code{"weighted"} (Li, Greene and Hu 2018: a subject censored before \eqn{t} counts as a case with its estimated
#'   probability of the event, from a neighbourhood of the predictor). All but \code{"ipcw"} are for one event type only.
#'   For \code{definition = "incident"}: the estimate of the
#'   coefficient \eqn{\gamma(t)} of the hazard model of the marker, \code{"cox"} (default; constant coefficient),
#'   \code{"schoenfeld"} (local linear smoothing of the scaled Schoenfeld residuals) or \code{"local"} (local linear
#'   partial likelihood); the last two allow the effect of the marker to change over time (Heagerty and Zheng 2005).
#'   For \code{definition = "static"} there is one estimator, \code{"regression"}.
#' @param span for \code{estimator = "nne"}: half-width of the neighbourhood as a proportion of the subjects; for
#'   \code{"weighted"}: proportion of the subjects in the neighbourhood of a value of the predictor; for
#'   \code{"schoenfeld"} and \code{"local"}: proportion of the event times in the smoothing window; between 0 and 1. It has
#'   no default: Heagerty et al. (2000) note that values of order \eqn{n^{-1/3}} are consistent for \code{"nne"}, and
#'   Heagerty and Zheng (2005) used a window of order \eqn{n^{-1/5}} for the smoothed coefficients.
#' @param controls with competing risks and \code{estimator = "ipcw"}: \code{"all"} (every subject who is not a case,
#'   competing events included) or \code{"event_free"} (subjects without any event by \eqn{t}).
#' @param censoring,check_censoring censoring model of the weights, as in \code{\link{assess}} (only
#'   \code{estimator = "ipcw"}).
#' @param se \code{"estimated"}: the standard errors include the estimation of the censoring distribution;
#'   \code{"conservative"}: the weights are taken as known.
#' @param level confidence level.
#' @param weights case weights (vector or column name of \code{data}).
#' @param cluster cluster identifier (vector or column name of \code{data}) for cluster-robust standard errors.
#' @param predict prediction function for models of other packages, as in \code{\link{assess}}.
#' @param cutoff criteria for the choice of a threshold, any of \code{"youden"} (largest sensitivity + specificity - 1;
#'   Youden 1950), \code{"accuracy"} (largest proportion of correct classifications at the observed prevalence),
#'   \code{"sens"} (largest specificity with sensitivity at least \code{target}) and \code{"spec"} (largest sensitivity
#'   with specificity at least \code{target}), \code{"topleft"} (point closest to sensitivity 1 and specificity 1; Perkins
#'   and Schisterman 2006) and \code{"cost"} (smallest cost of the wrong classifications at the observed prevalence
#'   \eqn{p}, \eqn{r p (1 - sens) + (1 - p)(1 - spec)}, Lopez-Raton et al. 2014). Further criteria on the points of the
#'   curve (Lopez-Raton et al. 2014): \code{"sens_spec"} (sensitivity closest to specificity), \code{"max_min"} (largest
#'   of the smaller of the two), \code{"product"} (largest product), \code{"odds_ratio"} (largest diagnostic odds ratio,
#'   points with sensitivity or specificity 0 or 1 left out), \code{"kappa"} (largest agreement beyond chance),
#'   \code{"minimax"} (smallest of the larger of the two error rates weighted by the prevalence), \code{"ppv"} and
#'   \code{"npv"} (largest sensitivity, specificity, with a predictive value of at least \code{target}),
#'   \code{"ppv_npv"} (predictive values closest to each other), \code{"proc01"} (predictive values closest to 1) and
#'   \code{"min_p"} (largest chi-square of the two-by-two table, with the corrected p-value of Altman et al. 1994;
#'   binary outcome). Model-based Youden cut-offs for a binary outcome: \code{"youden_normal"},
#'   \code{"youden_boxcox"} and \code{"youden_kernel"} (Fluss et al. 2005) and \code{"youden_bagged"} (mean of the
#'   thresholds of the bootstrap samples, Thiele and Hirschfeld 2021; with \code{interval = "bootstrap"}).
#' @param smooth for a binary outcome: \code{"none"} (default; the empirical step curve), \code{"binormal"} (the curve
#'   \eqn{TPF = \Phi(a + b \Phi^{-1}(FPF))} fitted by maximum likelihood to the ordered values, Metz, Herman and Shen
#'   1998) or \code{"kernel"} (the distributions of the predictor among cases and among controls are each smoothed with a
#'   biweight kernel, Zou, Hall and Shapiro 1997). The AUC, partial area, cut-offs and plot are then those of the smoothed
#'   curve.
#' @param adjust for \code{smooth = "kernel"}: multiplier of both bandwidths (default 1: the bandwidth
#'   \eqn{0.9 \min(SD, IQR/1.34) n^{-1/5}} of each group).
#' @param thresholds for \code{smooth = "kernel"}: values of the predictor at which the sensitivity and specificity of the
#'   smoothed curve are reported with their confidence rectangle (rows \code{"threshold"} of \code{cutoffs}); the same
#'   values are used for every predictor.
#' @param target target value for the criteria \code{"sens"}, \code{"spec"}, \code{"ppv"} and \code{"npv"}.
#' @param test \code{"none"} (default) or \code{"venkatraman"}: permutation test that two predictors of a binary outcome
#'   have the same ROC curve (Venkatraman and Begg 1996), with \code{B} permutations; it can reject when the areas are
#'   equal and the curves cross.
#' @param eps for \code{cutoff = "min_p"}: the fraction of positives is kept between \code{eps} and \code{1 - eps}
#'   (default 0.05).
#' @param entry for \code{definition = "incident"}: entry times of subjects with delayed entry (vector or column name of
#'   \code{data}); taken from a fitted model with delayed entry when omitted.
#' @param tau for \code{definition = "incident"}: upper limit of the concordance index; default the last event time of the
#'   cause. For \code{definition = "static"} (required, no default): the controls are the subjects event-free at
#'   \code{tau}, and \code{times} may not exceed it.
#' @param link for \code{definition = "static"}: \code{"probit"} (default; the binormal model) or \code{"logit"} of the
#'   sensitivity.
#' @param basis,degree for \code{definition = "static"}: the sensitivity depends on the event time through a polynomial
#'   of degree 1 (default), 2 or 3 in \code{log(time)} (\code{basis = "log"}, default) or \code{time}
#'   (\code{"linear"}).
#' @param rho for \code{definition = "static"}: weight of the subjects censored before \code{tau} (default 1); 0 leaves
#'   them out (Cai et al. 2003).
#' @param trim for \code{definition = "static"}: the coefficients of the event time are estimated from the thresholds
#'   between the sample quantiles \code{trim} and \code{1 - trim} of the marker (default 0.02).
#' @param cost for \code{cutoff = "cost"}: cost \eqn{r} of a false negative relative to that of a false positive (default
#'   1, the same as \code{"accuracy"}).
#' @param interval confidence intervals of the AUC and of the paired differences: \code{"if"} (influence functions; the
#'   default where they exist, that is binary outcomes and \code{estimator = "ipcw"}), \code{"bootstrap"} (percentile
#'   intervals, standard deviation of the samples as standard error, intervals of the cut-offs as well) or
#'   \code{"none"} (the default elsewhere).
#' @param band \code{"none"} (default), \code{"pointwise"} (percentile bootstrap band of the curve at fixed false
#'   positive rates) or \code{"simultaneous"} (band of AUC\eqn{(t)} and of its paired differences over all the
#'   \code{times} together, Blanche et al. 2013; \code{estimator = "ipcw"} with at least two times).
#' @param B number of bootstrap samples or multiplier draws (at least 100; default 1000), and of bootstrap replicates of
#'   \code{validation = "bootstrap"} (default 200).
#' @param seed,rng seed and generator of the resampling: \code{rng = "R"} (default) uses R's generator, \code{"core"} the
#'   generator of the C++ core, which needs a whole number as \code{seed}.
#' @param landmark one time \eqn{s}: evaluate the subjects still at risk at \eqn{s}, with \code{times} counted from it,
#'   as in \code{\link{assess}} (\code{definition = "cumulative"}). \code{time} and \code{status} are needed for markers, predicted risks and
#'   landmark supermodels. A model fitted with delayed entry is evaluated in this way only.
#' @param fit,validation,folds validation of the AUC by refitting, as in \code{\link{assess}}: \code{fit} is
#'   \code{function(data)} (or a named list of such functions) returning the fitted model (default: a model of this package is
#'   refitted from its stored call), \code{validation} is
#'   \code{"cv"} (\code{folds}-fold cross-validation, default 10) or \code{"bootstrap"} (optimism correction).
#' @param partial two numbers between 0 and 1, the range of the specificity (or of the sensitivity, see \code{focus})
#'   over which the partial area under each curve is computed, for example \code{c(0.9, 1)} (McClish 1989; for
#'   time-dependent curves an extension, see Details); \code{NULL} (default): none.
#' @param focus quantity to which \code{partial} refers: \code{"specificity"} (default) or \code{"sensitivity"}.
#' @details A subject is classified as positive when the predictor is at least the threshold. The area is computed by the
#'   trapezoidal rule, so that tied values count one half. Positive and negative predictive values are those of Uno et
#'   al. (2007) for the weighting estimator (weighted true positives over weighted positives, weighted true negatives over weighted negatives; both lie in [0, 1]) and of Zheng et al. (2008) for the other two. Standard errors of the AUC come
#'   from the influence functions of Blanche et al. (2013), for a binary outcome from DeLong et al. (1988); differences
#'   between predictors are tested with the paired form of the same variance. No standard error is computed for
#'   \code{estimator = "km"} and \code{"nne"}. A cut-off chosen on the data that are used to report its sensitivity and
#'   specificity gives optimistic values.
#'
#'   With \code{definition = "incident"} the sensitivity at \eqn{t} is the share of the risk set above the threshold, each
#'   subject weighted by \eqn{\exp\{M\gamma(t)\}}, and the false positive rate is the share among the subjects of the risk
#'   set who have no event at \eqn{t} (Heagerty and Zheng 2005). With competing risks \eqn{\gamma(t)} is that of the
#'   cause-specific hazard and the controls are free of every cause (Saha and Heagerty 2010). The marker must have one
#'   value per subject: a numeric vector, or the linear predictor of a \code{cox}, \code{fg}, Cox \code{csc}, \code{coxph}
#'   or \code{cph} fit. The concordance index is \eqn{\sum AUC(t_j) w_j / \sum w_j} over the event times up to \code{tau},
#'   with \eqn{w_j} proportional to the Kaplan-Meier density times survival at \eqn{t_j}; it is not computed with competing
#'   events. No standard error and no predictive values are computed, and \code{censoring}, \code{controls}, \code{se},
#'   \code{cluster} and \code{cutoff = "accuracy"} are refused.
#'
#'   With \code{definition = "static"} the sensitivity is the regression model \eqn{P(Y \ge y | T = t) =
#'   g\{\alpha' \eta(t) + h(y)\}} for \eqn{t \le \tau}{t <= tau}, with \eqn{g} the inverse of \code{link},
#'   \eqn{\eta} the polynomial basis and \eqn{h} unspecified, and the false positive rate \eqn{P(Y \ge y | T > \tau)}
#'   is unspecified (Cai et al. 2003, models (3) and (4) without covariates). The estimating equations are first solved
#'   with the subjects whose status at \code{tau} is known; with \code{rho > 0} they are solved again with the censored
#'   subjects, each contributing the probability that its marker exceeds the threshold given that it was event-free at
#'   the censoring time, computed with the Kaplan-Meier estimator. The distribution of the marker on the chosen
#'   quantiles weights the thresholds. With \code{rho > 0} the estimated curve need not be exactly monotone. No standard
#'   error and no predictive values are computed; delayed entry, competing events, \code{censoring}, \code{controls},
#'   \code{se}, \code{cluster}, \code{span} and \code{cutoff = "accuracy"} are refused. Covariate effects on the
#'   sensitivity and repeated measurements of a marker, which the models of Cai et al. also cover, are not available.
#'
#'   With \code{partial = c(lo, hi)} the area of the empirical curve over the false positive rates \eqn{a = 1 - hi} to
#'   \eqn{b = 1 - lo} is computed by the trapezoidal rule, with linear interpolation at the limits (McClish 1989). Its
#'   largest value is \eqn{b - a} and that of the chance line \eqn{(b - a)(a + b)/2}; the standardised value
#'   \eqn{[1 + (A - chance)/(b - a - chance)]/2} is on the scale of the AUC and equals it for the whole range. With
#'   \code{focus = "sensitivity"} the same is done with the roles of cases and controls exchanged: the specificity is
#'   integrated over the sensitivities from \code{lo} to \code{hi}. The variance that McClish gives is that of binormal
#'   curves; for the empirical curve computed here use \code{interval = "bootstrap"}. The range is to be chosen before
#'   the data are seen. For time-dependent curves the same area is computed for the curve at each of the \code{times}
#'   (an extension: McClish defines it for a binary outcome). Where an estimator gives a curve that is not monotone
#'   (\code{"km"}, \code{"nne"}, the static definition), the area is integrated with sign along the path of the points,
#'   so that the whole range gives the reported AUC. The band, the simultaneous band and the validation refer to the AUC
#'   only.
#'
#'   The bootstrap draws subjects, or whole clusters, with replacement; estimated censoring weights are estimated again in
#'   every sample and supplied weights are resampled. Predicted risks of fitted models are resampled with the subjects
#'   without refitting, so these intervals describe the sampling of the evaluation data, not of the fit (use
#'   \code{validation} for the optimism of the fit). The interval of a cut-off contains the variation of its selection
#'   (Fluss et al. 2005). Percentile intervals of the smoothed incident estimators include their smoothing bias.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXROC} with slots \code{curves} (one row per point: source, time, threshold,
#'   sensitivity, specificity, ppv, npv), \code{auc} (source, time, auc, se, lower, upper), \code{compare} (paired
#'   differences of the AUCs), \code{cutoffs}, \code{auct} (incident and static definitions: AUC at every event time,
#'   with the coefficient of the hazard model for the former) and \code{concordance} (incident definition only),
#'   \code{coefficients} and \code{baseline} (static definition only: the coefficients of the basis of the event time, and
#'   \eqn{h(y)} at every threshold; infinite where the sensitivity is 0 or 1 at every time), \code{band} (pointwise band:
#'   source, time, fpr, lower, upper), \code{validation} (apparent and validated AUC), \code{notes} and the settings used.
#'   With \code{partial} \code{auc} has \code{pauc} and \code{pauc_std} (with the bootstrap also \code{pauc_se} and the
#'   limits of both) and \code{compare} has \code{pauc_diff} (with the bootstrap also \code{pauc_se}, limits and
#'   \code{pauc_p}).
#'   With \code{interval = "bootstrap"} \code{cutoffs} has the limits of the threshold, sensitivity and specificity, and with
#'   \code{band = "simultaneous"} \code{auc} and \code{compare} have \code{band_lower} and \code{band_upper}.
#'   With \code{smooth} \code{curves} are those of the smoothed curve (with a binormal curve \code{threshold} is \code{NA}),
#'   \code{smooth} has the parameters (\code{a}, \code{b} and standard errors, or the bandwidths, with the empirical AUC)
#'   and \code{empirical} the empirical curve.
#'
#' \strong{Smoothed curves (binary outcome).} The binormal curve assumes that some increasing transformation of the
#' predictor is normal both among the cases and among the controls; the transformation is not needed, only the order of
#' the values is used, so the fit does not change under it. The categories of the likelihood are the runs of one outcome
#' in the ordered values, all of which are kept. Its parameters \eqn{a} and \eqn{b} are printed with standard errors, the
#' area is \eqn{\Phi(a / \sqrt{1 + b^2})} with a delta-method standard error, and a point of the curve has no threshold
#' on the scale of the predictor. The kernel curve makes no assumption about the form of the curve, but depends on the
#' bandwidth and on the scale of the predictor: a predictor with a long tail is better transformed first (for example by
#' its logarithm): in a simulation with log-normal values taken as they are and a true AUC of 0.9 the kernel AUC was
#' 0.02 to 0.03 too low and its 95\% interval covered the true value in 64 to 76\% of the samples, against 94 to 95\% after
#' the logarithm. Its AUC is the trapezoidal area of the smoothed curve with the standard error of the empirical area
#' and an interval on the scale \eqn{-\log(1 - AUC)} (Zou et al. 1997). Intervals of the difference of two smoothed areas,
#' of partial areas come from \code{interval = "bootstrap"}, in which each sample is smoothed again.
#'
#' \strong{Intervals of the kernel curve} from the formulas of Zou et al. (1997), used unless
#' \code{interval = "bootstrap"} or \code{cluster} is given. With \code{band = "pointwise"} the band is the vertical
#' interval of the sensitivity at a false positive rate, on the logit scale (their eq. 4-6); there is none where the
#' smoothed sensitivity is 0 or 1, and near the corners of the plot, where one density almost vanishes, it can be very
#' wide and irregular. At a threshold, chosen by \code{cutoff} or given by \code{thresholds}, sensitivity and specificity
#' each have an interval on the logit scale, and the two form a confidence rectangle, drawn in the plot; each side holds
#' at \code{level}, the rectangle as a whole at about its square (0.90 for 0.95), and a threshold chosen from the same
#' data is treated as fixed. The partial area has a standard error from their eq. 8 and an interval on the scale
#' \eqn{-\log(width - area)} (the square of the width of the subintervals is used where the paper writes \eqn{1/N^2},
#' which holds for a range of width 1 only). With \code{smooth = "binormal"}, and for cut-offs, areas and the band with
#' \code{interval = "bootstrap"}, the intervals are those of the bootstrap; \code{thresholds} keep their rectangles. \code{as.data.frame(x, what = "smooth")} gives the parameters or bandwidths and
#' \code{what = "empirical"} the empirical curve, which the plot shows as a thin line.
#'
#' \strong{Plot.} \code{plot(x, what = c("curve", "auc"), time = NULL)} and \code{ggplot2::autoplot(x)} draw the curves or
#' the AUC over time; \code{title}, \code{subtitle}, \code{xlab} and \code{ylab} replace the texts (\code{NULL} removes
#' one), and so does \code{caption} (the note under the figure). \code{legend = FALSE} removes the legend,
#' \code{reference = FALSE} the line of no separation, and \code{col}, \code{lty} (one value per curve, recycled) and
#' \code{lwd} set the colours, line types and width. Everything drawn besides the curves can be left out, without computing again: \code{band = FALSE} (the pointwise
#' band of the curve, or the simultaneous band of AUC\eqn{(t)}), \code{intervals = FALSE} (the confidence rectangles of a
#' kernel curve with their points, or the vertical intervals of AUC\eqn{(t)}), \code{empirical = FALSE} (the empirical
#' curve behind a smoothed one) and \code{partial = FALSE} (the strip of the partial area). All are \code{TRUE} by
#' default; the caption describes what is drawn.
#'
#' \strong{Interpreting the result:} an AUC of 1 means that every case has a higher value than every control, 0.5 that
#' the predictor does not separate them. The value at time \eqn{t} refers to events by \eqn{t}, not to the whole
#' follow-up. A pointwise interval or band holds for one time or false positive rate, a simultaneous band for all the
#' times together. With \code{definition = "incident"} it refers to the subjects still at risk at \eqn{t}; at late times the
#' risk set is small and AUC\eqn{(t)} varies strongly. With \code{definition = "static"} a negative coefficient of the
#' event time (probit or logit scale) means that the marker of those who fail later is closer to that of the controls,
#' and AUC\eqn{(t)} is a smooth function implied by the model, not a separate estimate at each time.
#'
#' A standardised partial area of 0.5 means no better than chance within the range, 1 a perfect curve there; it can be
#' below 0.5 where the curve is under the diagonal, which is noted. Partial areas over different ranges are not
#' comparable. With a time-dependent curve it refers, like the AUC, to the cases and controls at that time.
#'
#' \strong{Assumptions and how to check them:} censoring independent of the event time and the predictors for the
#' marginal weights (give \code{censoring = ~ x} when it depends on covariates) and for \code{"km"}; \code{"nne"} allows
#' censoring to depend on the predictor. The incident definition assumes censoring independent of the event time and the
#' marker and, for \code{"cox"}, a hazard ratio of the marker that is constant in time (check with \code{\link{ph_test}};
#' otherwise use \code{"schoenfeld"} or \code{"local"}). The static definition assumes censoring independent of the
#' event time and the marker and the chosen form of the dependence on the event time, the same at every threshold;
#' compare with a higher \code{degree} or with the other \code{basis}.
#'
#' \strong{Messages and common problems:} no curve at a time without a case or a control; times beyond the last observed
#' time give unreliable values and a warning; a curve of \code{estimator = "km"} need not be monotone. Bootstrap samples
#' in which no estimate exists at a time are left out and counted in a note. The static
#' definition stops when \code{tau} leaves no case or no control, or when the event times cannot determine the
#' coefficients. With \code{smooth = "binormal"} there is no estimate when the cases and controls are completely
#' separated or give fewer than three runs. Weights cannot be used with \code{smooth}; with \code{cluster} the intervals
#' come from the bootstrap only. A smoothed curve that departs visibly from the empirical one does not fit: for
#' \code{"binormal"} try \code{"kernel"}, for \code{"kernel"} a smaller \code{adjust} or a transformed predictor.
#'
#' \strong{Works with:} every model for which \code{\link{assess}} computes predicted risks, \code{\link{risk_input}},
#' and numeric markers; with \code{definition = "incident"} and \code{"static"} numeric markers and models with a linear
#' predictor.
#'
#' \strong{Validation:} compared with \code{timeROC}, \code{survivalROC}, \code{pROC} and, for the incident definition,
#' \code{risksetROC}; no package computes the static definition, which was compared with the binary regression of
#' \code{stats::glm} (\code{rho = 0}) and with the true values in a simulation. The binormal fit was compared with a general
#' optimiser applied to the same likelihood and the kernel curve with \code{stats::density} and numerical integration;
#' \code{pROC} smooths by a least squares line on the normal deviate scale and by a Gaussian kernel, so its values differ. The analytic intervals of the kernel curve agree with the formulas written out in R; in a
#' simulation with normal values (50 to 200 per group) the 95\% intervals of the band, of the two sides of the rectangle and
#' of the partial area covered the true value in 94 to 98\% of the samples.
#' @references Blanche P, Dartigues JF, Jacqmin-Gadda H (2013). \emph{Statistics in Medicine} 32:5381-5397.
#'
#' Fluss R, Faraggi D, Reiser B (2005). \emph{Biometrical Journal} 47:458-472.
#'
#' Perkins NJ, Schisterman EF (2006). \emph{American Journal of Epidemiology} 163:670-675.
#'
#' Heagerty PJ, Lumley T, Pepe MS (2000). \emph{Biometrics} 56:337-344.
#'
#' Heagerty PJ, Zheng Y (2005). \emph{Biometrics} 61:92-105.
#'
#' Saha P, Heagerty PJ (2010). \emph{Biometrics} 66:999-1011.
#'
#' McClish DK (1989). \emph{Medical Decision Making} 9:190-195.
#'
#' Metz CE, Herman BA, Shen JH (1998). \emph{Statistics in Medicine} 17:1033-1053.
#'
#' Zou KH, Hall WJ, Shapiro DE (1997). \emph{Statistics in Medicine} 16:2143-2156.
#'
#' Cai T, Pepe MS, Lumley T, Zheng Y, Jenny NS (2003). \emph{UW Biostatistics Working Paper Series}, Paper 188.
#'
#' All references: \code{sx_references("roc_curve")}.
#' @seealso \code{\link{assess}}, \code{\link{decision_curve}}, \code{\link{risk_input}}.
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(x = rnorm(n), z = rnorm(n))
#' t0 <- rexp(n, exp(d$x)); cc <- rexp(n, 0.5)
#' d$time <- pmin(t0, cc)
#' d$status <- as.integer(t0 <= cc)
#' r <- roc_curve(list(x = "x", z = "z"), time = "time", status = "status", data = d, times = c(0.5,
#'   1))
#' r
#' plot(r, time = 1)
#' plot(r, what = "auc")
#' ## incident cases: AUC(t) over follow-up and the concordance index
#' i <- roc_curve(d$x, time = d$time, status = d$status, definition = "incident",
#'                estimator = "schoenfeld", span = 0.6)
#' i
#' plot(i, what = "auc")
#' ## incident cases and static controls
#' s <- roc_curve(d$x, time = d$time, status = d$status, definition = "static", tau = 1.5)
#' s
#' plot(s, what = "auc")
#' ## bootstrap intervals and pointwise band; simultaneous band of AUC(t)
#' b <- roc_curve(d$x, time = d$time, status = d$status, times = 1, cutoff = c("youden", "topleft"),
#'                interval = "bootstrap", band = "pointwise", B = 200, seed = 1)
#' b
#' plot(b)
#' plot(roc_curve(d$x, time = d$time, status = d$status, times = c(0.25, 0.5, 0.75, 1),
#'                band = "simultaneous", seed = 1), what = "auc")
#' ## validated AUC of a model
#' f <- function(data) cox(Event(time, status) ~ x + z, data = data)
#' roc_curve(f(d), data = d, times = 1, fit = f, validation = "cv", seed = 1)
#' ## a binary outcome
#' y <- rbinom(n, 1, plogis(d$x))
#' roc_curve(d$x, outcome = y, cutoff = c("youden", "sens"), target = 0.9)
#' ## partial area for specificities of at least 0.8, with bootstrap intervals
#' q <- roc_curve(list(x = d$x, z = d$z), outcome = y, partial = c(0.8, 1), interval = "bootstrap",
#'                B = 200, seed = 1, cutoff = NULL)
#' q
#' plot(q)
#' ## the same range for the curves at two times
#' roc_curve(d$x, time = d$time, status = d$status, times = c(0.5, 1), partial = c(0.8, 1),
#'   cutoff = NULL)
#' ## smoothed curves of a binary outcome: binormal (maximum likelihood) and kernel
#' plot(roc_curve(list(x = d$x, z = d$z), outcome = y, smooth = "binormal"))
#' k <- roc_curve(d$x, outcome = y, smooth = "kernel", interval = "bootstrap", B = 200, seed = 1)
#' k
#' plot(k)
#' ## analytic band, confidence rectangles at two thresholds and the partial area of the kernel curve
#' a <- roc_curve(d$x, outcome = y, smooth = "kernel", band = "pointwise", thresholds = c(0, 1),
#'   cutoff = NULL,
#'                partial = c(0.8, 1))
#' a
#' plot(a)
#' plot(a, band = FALSE, intervals = FALSE)
#' plot(a, title = "Marker", caption = NULL, legend = FALSE, reference = FALSE, col = "black")
#' @aliases SurvXROC
#' @export
roc_curve <- function(x, time = NULL, status = NULL, data = NULL, outcome = NULL, times = NULL, cause = NULL,
                      definition = c("cumulative", "incident", "static"), estimator = NULL, span = NULL, controls = c("all", "event_free"), censoring = NULL,
                      check_censoring = TRUE, se = c("estimated", "conservative"), level = 0.95, weights = NULL, cluster = NULL,
                      predict = NULL, cutoff = "youden", target = NULL, entry = NULL, tau = NULL,
                      link = c("probit", "logit"), basis = c("log", "linear"), degree = 1L, rho = 1, trim = 0.02,
                      cost = 1, interval = c("if", "bootstrap", "none"), band = c("none", "pointwise", "simultaneous"), B = 1000L, seed = NULL,
                      rng = c("R", "core"), landmark = NULL, fit = NULL, validation = c("none", "cv", "bootstrap"), folds = 10L,
                      partial = NULL, focus = c("specificity", "sensitivity"), smooth = c("none", "binormal", "kernel"), adjust = 1, thresholds = NULL,
                      test = c("none", "venkatraman"), eps = 0.05) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data_frame(data)
  cl <- match.call()
  env <- parent.frame()
  given <- c(estimator = !missing(estimator), controls = !missing(controls), se = !missing(se))
  definition <- match.arg(definition)
  incident <- definition == "incident"; static <- definition == "static"
  regression <- c(link = !missing(link), basis = !missing(basis), degree = !missing(degree), rho = !missing(rho), trim = !missing(trim))
  if (!static && any(regression)) stop(paste(names(regression)[regression], collapse = ", "), ": used only with definition = \"static\"", call. = FALSE)
  allowed <- if (incident) c("cox", "schoenfeld", "local") else if (static) "regression" else c("ipcw", "km", "nne", "recursive", "cox", "weighted")
  if (is.null(estimator)) estimator <- allowed[1L]
  if (!is.character(estimator) || length(estimator) != 1L || !estimator %in% allowed)
    stop("with definition = \"", definition, "\" estimator must be one of ", paste0("\"", allowed, "\"", collapse = ", "), call. = FALSE)
  controls <- match.arg(controls); se <- match.arg(se)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  cutoff <- .roc_cutoff_args(cutoff, target, cost, !missing(cost))
  band <- match.arg(band); rng <- match.arg(rng); validation <- match.arg(validation)
  if (!is.null(partial)) {
    if (!is.numeric(partial) || length(partial) != 2L || any(!is.finite(partial)) || any(partial < 0) || any(partial > 1) || partial[1L] == partial[2L])
      stop("partial must be two different numbers between 0 and 1, the limits of the range of the specificity (or sensitivity, see focus)", call. = FALSE)
    partial <- sort(as.double(partial))
    partial <- list(lo = partial[1L], hi = partial[2L], focus = match.arg(focus))
  } else if (!missing(focus)) stop("focus is used only with partial =", call. = FALSE)
  smooth <- match.arg(smooth)
  test <- match.arg(test)
  if (test != "none" && (is.null(outcome) || smooth != "none" || !is.null(weights) || !is.null(cluster)))
    stop("test = \"venkatraman\" (Venkatraman & Begg 1996) compares the empirical curves of markers of a binary outcome: it is used with outcome =, without smooth =, weights = and cluster =", call. = FALSE)
  if (!missing(eps) && !"min_p" %in% cutoff) stop("eps is used only with cutoff = \"min_p\"", call. = FALSE)
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps < 0 || eps >= 0.5) stop("eps must be at least 0 and below 0.5", call. = FALSE)
  model_cuts <- intersect(cutoff, .roc_model_criteria)
  if ((length(model_cuts) || "min_p" %in% cutoff) && (is.null(outcome) || smooth != "none"))
    stop("cutoff = \"", c(model_cuts, "min_p")[1L], "\" is defined for the empirical curve of a binary outcome (outcome =, smooth = \"none\")", call. = FALSE)
  if (length(setdiff(model_cuts, "youden_bagged")) && !is.null(weights)) stop("cutoff = \"", model_cuts[1L], "\" has no weighted form", call. = FALSE)
  if (smooth != "none") {
    if (is.null(outcome)) stop("smooth = \"", smooth, "\" smooths the curve of a binary outcome (outcome =); the time-dependent curves are not smoothed",
                               if (static) " (definition = \"static\" with link = \"probit\" is already a binormal model)", call. = FALSE)
    if (!is.null(weights)) stop("weights = cannot be used with smooth =: the sources of the smoothed curves define neither a weighted likelihood nor a weighted bandwidth", call. = FALSE)
    if (!missing(adjust) && smooth != "kernel") stop("adjust is used only with smooth = \"kernel\"", call. = FALSE)
    if (!is.numeric(adjust) || length(adjust) != 1L || !is.finite(adjust) || adjust <= 0) stop("adjust must be a positive number, the multiplier of the bandwidths", call. = FALSE)
  } else if (!missing(adjust)) stop("adjust is used only with smooth = \"kernel\"", call. = FALSE)
  if (!is.null(thresholds)) {
    if (smooth != "kernel") stop("thresholds = gives the confidence rectangles of the kernel curve (Zou et al. 1997): it is used only with smooth = \"kernel\"", call. = FALSE)
    if (!is.numeric(thresholds) || !length(thresholds) || any(!is.finite(thresholds))) stop("thresholds must be finite numbers, values of the predictor", call. = FALSE)
    thresholds <- unique(as.double(thresholds))
  }
  if (!is.null(landmark)) {
    if (!is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0) stop("landmark must be one finite, non-negative time", call. = FALSE)
    if (definition != "cumulative" || !is.null(outcome))
      stop("landmark = is the evaluation of the subjects still at risk at that time: it is used with definition = \"cumulative\" and time and status", call. = FALSE)
  }
  if (validation == "none" && (!is.null(fit) || !missing(folds))) stop("fit = and folds are used only with validation = \"cv\" or \"bootstrap\"", call. = FALSE)
  if (validation != "none") {
    if (definition != "cumulative" || !is.null(outcome) || !is.null(landmark) || (!is.null(estimator) && estimator != "ipcw") ||
        given[["controls"]] || !is.null(censoring))
      stop("validation by refitting is that of assess(): definition = \"cumulative\" with time and status and the default estimator, controls and censoring, without landmark =", call. = FALSE)
  }
  # NA: the influence-function intervals where they exist, none otherwise
  interval <- if (missing(interval)) NA_character_ else match.arg(interval)
  # the pointwise band of a kernel curve is analytic unless the bootstrap is asked for (or needed: clusters)
  own_band <- smooth == "kernel" && band == "pointwise" && is.null(cluster) && (is.na(interval) || interval == "if")
  resample <- identical(interval, "bootstrap") || (band != "none" && !own_band)
  if (!resample && validation == "none" && test == "none" && (!missing(B) || !is.null(seed) || rng != "R"))
    stop("B, seed and rng are used only with interval = \"bootstrap\", band =, validation = or test =", call. = FALSE)
  analytic <- definition == "cumulative" && (!is.null(outcome) || estimator == "ipcw")
  if (smooth != "none" && !is.null(cluster)) {
    if (identical(interval, "if")) stop("there is no cluster-robust standard error for a smoothed curve; use interval = \"bootstrap\" (whole clusters are resampled)", call. = FALSE)
    analytic <- FALSE
  }
  if (identical(interval, "if") && !analytic)
    stop("there is no influence-function standard error for ", if (definition == "cumulative") paste0("estimator = \"", estimator, "\"")
         else paste0("definition = \"", definition, "\""), "; use interval = \"bootstrap\"", call. = FALSE)
  if (is.na(interval)) interval <- if (analytic) "if" else "none"
  if (band == "simultaneous" && !(analytic && is.null(outcome)))
    stop("band = \"simultaneous\" is the band of AUC(t) over several times from the influence functions: definition = \"cumulative\" with estimator = \"ipcw\" and time and status", call. = FALSE)
  # resampling draws of the validation: the same seed as the intervals; 200 replicates by default, as assess()
  val <- NULL
  if (validation != "none") {
    val <- list(method = validation, fit = fit, folds = folds, B = if (missing(B)) 200L else B,
                seed = .resolve_seed(seed, rng, need = TRUE))
    if (is.null(seed)) seed <- as.numeric(val$seed)
  }
  boot <- NULL
  if (resample) {
    if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 100 || B != round(B)) stop("B must be a whole number >= 100", call. = FALSE)
    boot <- list(B = as.integer(B), seed = .resolve_seed(seed, rng, need = TRUE)); .sx_seed_used <- boot$seed
  }
  perm <- NULL
  if (test != "none") {
    if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 100 || B != round(B)) stop("B must be a whole number >= 100", call. = FALSE)
    perm <- list(B = as.integer(B), seed = if (is.null(boot)) .resolve_seed(seed, rng, need = TRUE) else boot$seed)
    .sx_seed_used <- perm$seed
  }
  if ("youden_bagged" %in% cutoff && !identical(interval, "bootstrap"))
    stop("cutoff = \"youden_bagged\" is the mean of the Youden thresholds of bootstrap samples (Thiele & Hirschfeld 2021): use it with interval = \"bootstrap\"", call. = FALSE)
  opt <- list(interval = interval, band = if (own_band) "analytic" else band, thresholds = thresholds, boot = boot, cutoff = cutoff, target = target, cost = cost, val = val, landmark = landmark, partial = partial, smooth = smooth, adjust = adjust, perm = perm, eps = eps)
  if (!incident && !is.null(entry)) stop("entry is used only with definition = \"incident\"", call. = FALSE)
  if (!incident && !static && !is.null(tau)) stop("tau is used only with definition = \"incident\" or \"static\"", call. = FALSE)
  sources <- .roc_sources(x, data)
  marker <- vapply(sources, is.numeric, logical(1))
  if (!is.null(outcome)) {
    used <- c(time = !is.null(time), status = !is.null(status), times = !is.null(times), cause = !is.null(cause),
              censoring = !is.null(censoring), span = !is.null(span), given, predict = !is.null(predict), definition = incident || static,
              entry = !is.null(entry), tau = !is.null(tau))
    if (any(used)) stop("with a binary outcome (outcome =) the arguments ", paste(names(used)[used], collapse = ", "),
                        " have no meaning: there is no follow-up time and no censoring", call. = FALSE)
    if (!all(marker)) stop("with a binary outcome give numeric markers (for a model of a binary outcome, its fitted probabilities); ",
                           "the models of this package predict the risk by a time: use time and status", call. = FALSE)
    return(.roc_binary(cl, sources, outcome, data, weights, cluster, level, opt))
  }
  if (incident) {
    used <- c(censoring = !is.null(censoring), check_censoring = !missing(check_censoring), given[c("controls", "se")],
              cluster = !is.null(cluster), predict = !is.null(predict))
    if (any(used)) stop("definition = \"incident\" uses the risk sets of the subjects, without censoring weights or analytic standard errors: ",
                        paste(names(used)[used], collapse = ", "), " = cannot be given", call. = FALSE)
    .roc_no_prevalence(cutoff)
    if (estimator == "cox" && !is.null(span)) stop("span is used only with estimator = \"schoenfeld\" or \"local\"", call. = FALSE)
    if (estimator != "cox" && (!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0 || span > 1))
      stop("estimator = \"", estimator, "\" needs span, the proportion of the event times in the smoothing window (between 0 and 1)", call. = FALSE)
    return(.roc_incident(cl, sources, time, status, data, times, cause, estimator, span, level, weights, opt, entry, tau))
  }
  if (static) {
    used <- c(censoring = !is.null(censoring), check_censoring = !missing(check_censoring), given[c("controls", "se")],
              cluster = !is.null(cluster), predict = !is.null(predict), span = !is.null(span))
    if (any(used)) stop("definition = \"static\" is a binary regression without censoring weights, smoothing or analytic standard errors: ",
                        paste(names(used)[used], collapse = ", "), " = cannot be given", call. = FALSE)
    .roc_no_prevalence(cutoff)
    link <- match.arg(link); basis <- match.arg(basis)
    if (!is.numeric(degree) || length(degree) != 1L || is.na(match(degree, 1:3))) stop("degree must be 1, 2 or 3", call. = FALSE)
    if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho < 0) stop("rho must be a non-negative number", call. = FALSE)
    if (!is.numeric(trim) || length(trim) != 1L || !is.finite(trim) || trim < 0 || trim >= 0.5) stop("trim must be at least 0 and below 0.5", call. = FALSE)
    if (is.null(tau)) stop("definition = \"static\" needs tau, the time that separates the cases (event up to tau) from the controls (event free at tau)", call. = FALSE)
    if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) stop("tau must be a positive number", call. = FALSE)
    return(.roc_static(cl, sources, time, status, data, times, cause, level, weights, opt, tau, link, basis, as.integer(degree), rho, trim))
  }
  if (!estimator %in% c("nne", "weighted") && !is.null(span)) stop("span is used only with estimator = \"nne\" or \"weighted\"", call. = FALSE)
  if (estimator == "weighted" && (!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0 || span >= 1))
    stop("estimator = \"weighted\" needs span, the proportion of the subjects in the neighbourhood of a marker value (between 0 and 1; Li et al. 2018)", call. = FALSE)
  if (estimator == "nne" && (!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0 || span >= 1))
    stop("estimator = \"nne\" needs span, the half-width of the neighbourhood as a proportion of the subjects (between 0 and 1; ",
         "Heagerty et al. 2000 use values of order n^(-1/3))", call. = FALSE)
  if (estimator != "ipcw") {
    used <- c(censoring = !is.null(censoring), given[c("controls", "se")])
    if (any(used)) stop("estimator = \"", estimator, "\" uses no censoring weights: ", paste(names(used)[used], collapse = ", "), " = cannot be given", call. = FALSE)
  }
  # the cause, the outcome and the evaluation data
  models <- sources[!marker]
  if (length(models)) models <- .assess_inputs(models, landmark)
  rcause <- unique(vapply(Filter(function(i) S7::S7_inherits(i, SurvXRisk), models), function(i) i@cause, integer(1)))
  if (length(rcause) > 1L) stop("the risk_input objects refer to different causes (", paste(rcause, collapse = ", "), ")", call. = FALSE)
  if (is.null(cause)) cause <- if (length(rcause)) rcause else 1L
  if (!is.numeric(cause) || length(cause) != 1L || !is.finite(cause) || cause < 1 || cause != round(cause)) stop("cause must be one of the causes 1, 2, ...", call. = FALSE)
  cause <- as.integer(cause)
  if (length(rcause) && !identical(rcause, cause)) stop("cause = ", cause, " but the risk_input objects are for cause ", rcause, call. = FALSE)
  if (!is.null(landmark) && (is.null(time) != is.null(status) ||
      (is.null(time) && any(vapply(models, function(i) .assess_is_landmark_model(i) || S7::S7_inherits(i, SurvXRisk), logical(1))))))
    stop("with landmark = give time and status (the outcome of the whole follow-up, counted from the origin of the data)", call. = FALSE)
  oc <- .assess_outcome(models, time, status, data)
  entry <- .assess_entry(models, oc$data, length(oc$time))
  if (is.null(landmark)) .sx_refuse_entry("roc_curve", entry)
  K_all <- max(oc$status)
  labs <- names(sources)
  pf <- .assess_named(predict, labs, "predict", is.function)
  fg_others <- character(0)
  if (!is.null(landmark) && K_all > 1L) for (i in seq_along(models)) {   # as assess(): an fg() model is of one cause
    m <- models[[i]]
    if (!S7::S7_inherits(m, FineGrayFit) || S7::S7_inherits(m, LandmarkSuperFit) || !is.null(pf[[labs[!marker][i]]])) next
    attr(models[[i]], "sx_causes") <- .sx_fg_all_causes(m, K_all, list(function() eval(m@model_call$data, env), function() data), env, labs[!marker][i])
    fg_others <- c(fg_others, labs[!marker][i])
  }
  time <- oc$time; status <- oc$status; d <- oc$data; n <- length(time)
  des <- .assess_design(weights, cluster, d, n, "roc_curve")
  keep <- NULL; n_all <- n
  if (!is.null(landmark)) {
    # subjects event-free and under observation at the landmark; time counted from it (van Houwelingen 2007, sec. 2)
    at_risk <- .sx_cmp("gt", time, landmark)
    if (length(entry)) at_risk <- at_risk & .sx_cmp("le", entry, landmark)
    keep <- which(at_risk)
    if (length(keep) < 20L) stop("landmark = ", format(landmark), ": only ", length(keep), " of ", n, " subjects are still at risk at that time (at least 20 are needed)", call. = FALSE)
    time <- .sx_ew("sub", time[keep], landmark); status <- status[keep]
    if (!is.null(d)) d <- d[keep, , drop = FALSE]
    n <- length(keep)
    des <- .assess_design_sub(des, keep, "roc_curve")
  }
  if (!any(status == cause)) stop("no subject has the cause ", cause, " in the data", call. = FALSE)
  competing <- any(status > 0L & status != cause)
  if (competing && estimator != "ipcw") stop("estimator = \"", estimator, "\" is for one event type, but the data have competing events; use estimator = \"ipcw\"", call. = FALSE)
  if (is.null(times)) {
    rt <- lapply(Filter(function(i) S7::S7_inherits(i, SurvXRisk), models), function(i) i@times)
    fixed <- unlist(lapply(models, function(i) if (S7::S7_inherits(i, BinRegFit)) i@horizon else if (S7::S7_inherits(i, BinRegJointFit)) i@times
                                               else if ((S7::S7_inherits(i, LandmarkSuperFit) || S7::S7_inherits(i, LandmarkSuperCSCFit)) && !is.null(i@horizon)) i@horizon
                                               else if (S7::S7_inherits(i, PseudoGLMFit) && i@type %in% c("cuminc", "survival")) i@times))
    times <- if (length(rt) && length(rt) == length(sources)) Reduce(intersect, rt)
             else if (length(fixed)) unique(fixed)
             else .sx_signif(.sx_quantile(time[status == cause], c(0.25, 0.5, 0.75), type = 1L), 2L)
    if (!length(times)) stop("the risk_input objects have no time in common; give times =", call. = FALSE)
  }
  if (!is.numeric(times) || any(!is.finite(times)) || any(times <= 0)) stop("times must be positive numbers", call. = FALSE)
  times <- sort(unique(as.double(times))); nt <- length(times)
  notes <- c(.roc_left_note(oc), if (!is.null(landmark)) paste0("landmark ", format(landmark), ": ", n, " of ", n_all, " subjects are event-free and under observation at that time; ",
                                                          "times are counted from the landmark and the predictors are those of the window after it"),
             if (length(fg_others)) paste0(paste(fg_others, collapse = ", "), ": the risk after the landmark needs every cause; the other causes were fitted by fg() ",
                                           "with the same formula on the data of the model and the incidences made coherent (cif_coherent(); an extension)"))
  tmax <- .sx_reduce("max", time)
  beyond <- .sx_cmp("gt", times, tmax)
  if (any(beyond)) {
    msg <- paste0("UNRELIABLE VALUES at time ", paste(format(times[beyond]), collapse = ", "), ": it is beyond the last observed time (", format(tmax),
                  "), where no subject is under observation")
    notes <- c(notes, msg)
    warning("roc_curve(): ", msg, call. = FALSE)
  }
  values <- lapply(seq_along(sources), function(k) {
    if (marker[k]) {
      v <- sources[[k]]
      if (!is.null(keep) && length(v) == n_all && n_all != n) v <- v[keep]   # given for every subject: those at risk at the landmark
      if (length(v) != n) stop(labs[k], ": the marker has ", length(v), " values but there are ", n, " subjects", call. = FALSE)
      if (any(!is.finite(v))) stop(labs[k], ": the marker has missing or infinite values; remove those subjects from the data", call. = FALSE)
      return(matrix(as.double(v), n, nt))
    }
    r <- .assess_risk(models[[match(labs[k], labs[!marker])]], d, times, cause, n, labs[k], pf[[labs[k]]], landmark, keep, n_all, K_all)
    if (!is.null(attr(r, "note"))) notes <<- c(notes, attr(r, "note"))
    attr(r, "note") <- NULL
    r
  })
  W <- NULL; info <- NULL; cens <- NULL
  if (estimator == "ipcw") {
    w <- .assess_weights(censoring, time, status, d, times, cause, n, check_censoring, des$w)
    notes <- c(notes, w$notes)
    W <- w$W; info <- w$info
    if (se == "estimated") cens <- w$cens
    if (se == "estimated" && is.null(cens)) notes <- c(notes, "standard errors: the censoring weights were supplied by the user, so their estimation cannot be included; they are taken as known (conservative)")
  } else {
    if (opt$interval != "bootstrap") notes <- c(notes, paste0("no standard error or confidence interval is computed for estimator = \"", estimator, "\"; interval = \"bootstrap\" gives them"))
    if (estimator == "km") notes <- c(notes, "the Kaplan-Meier estimator need not give a monotone curve (Heagerty et al. 2000, sec. 2.2)")
    if (estimator == "recursive") notes <- c(notes, "the recursive estimator need not give a monotone curve (Chambless & Diao 2006)")
  }
  notes <- c(notes, .assess_design_notes_roc(des, estimator, opt$interval))
  M <- length(sources)
  if (band == "simultaneous" && nt < 2L) stop("band = \"simultaneous\" covers AUC(t) at all the times together: give at least two times", call. = FALSE)
  res <- .roc_cd(time, status, cause, unlist(lapply(values, as.double), use.names = FALSE), M, times, match(estimator, .roc_cumulative) - 1L,
                 if (is.null(span)) 0 else span, as.integer(controls == "event_free"), W, des$w, des$cl, cens, band == "simultaneous")
  curves <- .roc_curve_table(res, labs, times, nt)
  auc <- .roc_auc_table(res$auc, res$cov, labs, times, level)
  if (anyNA(auc$table$auc)) notes <- c(notes, paste0("no curve where there is no case or no control at a time: ",
                                                     paste(unique(paste0(auc$table$source, " at ", format(auc$table$time))[is.na(auc$table$auc)]), collapse = ", ")))
  events <- .assess_events(time, status, cause, times, des$w)
  if (any(events < 5)) notes <- c(notes, paste0("fewer than 5 subjects have the cause by time ", paste(format(times[events < 5]), collapse = ", "), ": the estimates at those times are unstable"))
  if (competing) notes <- c(notes, paste0("competing events present: controls are ", if (controls == "all") "all subjects who are not cases (competing events included)" else "the subjects without any event by the time", " (Blanche et al. 2013)"))
  cuts <- .roc_cutoffs(curves, cutoff, target, NULL, cost)
  out <- SurvXROC(model_call = cl, settings = .sx_settings(), kind = "survival", auct = NULL, concordance = NULL, curves = curves, auc = auc$table, compare = auc$compare, cutoffs = cuts, labels = labs,
                  times = times, cause = cause, n = as.integer(n), events = events, estimator = estimator, controls = controls,
                  span = span, level = level, censoring = info, notes = as.character(unique(notes)), interval = opt$interval, B = 0L, band = NULL, validation = NULL, partial = NULL)
  if (!is.null(opt$partial)) out <- .roc_partial_add(out, opt)
  if (!is.null(opt$val)) {
    # the AUC of assess(validation = ): refitting by the function(data) of fit =
    if (is.null(d)) stop("validation by refitting needs data (data = ): the training sets are rows of it", call. = FALSE)
    fits <- if (is.null(opt$val$fit)) .assess_refit_list(sources, labs, values, d, times, cause, pf, env) else .assess_fit_list(opt$val$fit, labs)
    if (all(vapply(fits, is.null, logical(1)))) stop("validation = \"", opt$val$method, "\" needs fit = function(data), which fits the model to a training set and returns a model (or a list of such functions named like the sources)", call. = FALSE)
    v <- .assess_validate(fits, labs, values, d, time, status, times, cause, pf, opt$val$method, opt$val$folds, opt$val$B,
                          opt$val$seed, 10L, level, cluster, des$w, des$cl)
    tab <- v$table
    if (!is.null(opt$partial)) out@notes <- c(out@notes, "validation refers to the AUC only, not to the partial area")
    out@validation <- .df(c(list(source = tab$source, time = tab$time, auc = tab$auc, auc_validated = tab$auc_validated),
                            if (opt$val$method == "bootstrap") list(optimism = tab$optimism_auc)))
    out@notes <- unique(c(out@notes, v$info, grep("Brier", v$notes, value = TRUE, invert = TRUE)))
  }
  if (!all(marker) && !is.null(opt$boot))
    out@notes <- c(out@notes, "bootstrap: the subjects are resampled with their predicted risks, the models are not refitted, so the intervals do not include the uncertainty of the fit")
  # the estimate in a sample of the subjects rr; supplied censoring weights are resampled, estimated ones are estimated again
  supplied <- estimator == "ipcw" && !is.null(W) && is.null(w$cens)
  refit <- function(rr) {
    v <- unlist(lapply(values, function(u) as.double(u[rr, , drop = FALSE])), use.names = FALSE)
    Wb <- NULL
    if (supplied) Wb <- W[rr, , drop = FALSE]
    else if (estimator == "ipcw" && !is.null(W))
      Wb <- .assess_weights(censoring, time[rr], status[rr], d[rr, , drop = FALSE], times, cause, length(rr), FALSE, des$w[rr])$W
    .roc_cd(time[rr], status[rr], cause, v, M, times, match(estimator, .roc_cumulative) - 1L,
            if (is.null(span)) 0 else span, as.integer(controls == "event_free"), Wb, des$w[rr], NULL, NULL)
  }
  if (band == "simultaneous") {
    out <- .roc_simband(out, res$aif, n, des$cl, opt)
    opt$band <- "none"
    if (opt$interval != "bootstrap") opt$boot <- NULL
  }
  .roc_bootstrap(out, refit, n, des$cl, opt, NULL)
}

# incident cases and dynamic controls (Heagerty & Zheng 2005; competing risks: Saha & Heagerty 2010)
.roc_incident <- function(cl, sources, time, status, data, times, cause, estimator, span, level, weights, opt, entry, tau) {
  marker <- vapply(sources, is.numeric, logical(1))
  models <- .roc_marker_models(sources, "incident")
  if (is.null(cause)) cause <- 1L
  if (!is.numeric(cause) || length(cause) != 1L || !is.finite(cause) || cause < 1 || cause != round(cause)) stop("cause must be one of the causes 1, 2, ...", call. = FALSE)
  cause <- as.integer(cause)
  oc <- .assess_outcome(models, time, status, data)
  time <- oc$time; status <- oc$status; d <- oc$data; n <- length(time)
  if (!any(status == cause)) stop("no subject has the cause ", cause, " in the data", call. = FALSE)
  competing <- any(status > 0L & status != cause)
  des <- .assess_design(weights, NULL, d, n, "roc_curve")
  entry <- .sx_column(entry, d, "entry")
  if (is.null(entry) && length(models)) entry <- .roc_model_entry(models[[1L]], d)
  if (!is.null(entry)) {
    if (!is.numeric(entry) || length(entry) != n || any(!is.finite(entry)) || any(entry < 0) || any(entry >= time))
      stop("entry must hold one non-negative entry time per subject, smaller than the follow-up time", call. = FALSE)
    entry <- as.double(entry)
  }
  if (is.null(times)) times <- .sx_signif(.sx_quantile(time[status == cause], c(0.25, 0.5, 0.75), type = 1L), 2L)
  if (!is.numeric(times) || any(!is.finite(times)) || any(times <= 0)) stop("times must be positive numbers", call. = FALSE)
  times <- sort(unique(as.double(times))); nt <- length(times)
  if (is.null(tau)) tau <- .sx_reduce("max", time[status == cause])
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) stop("tau must be a positive number", call. = FALSE)
  notes <- if (opt$interval != "bootstrap") "no standard error or confidence interval is computed for definition = \"incident\"; interval = \"bootstrap\" gives them" else character(0)
  tmax <- .sx_reduce("max", time)
  beyond <- .sx_cmp("gt", times, tmax)
  if (any(beyond)) {
    msg <- paste0("UNRELIABLE VALUES at time ", paste(format(times[beyond]), collapse = ", "), ": it is beyond the last observed time (", format(tmax),
                  "), where no subject is under observation")
    notes <- c(notes, msg)
    warning("roc_curve(): ", msg, call. = FALSE)
  }
  notes <- c(.roc_left_note(oc), notes)
  labs <- names(sources)
  values <- .roc_values(sources, models, d, cause, n, "incident")
  if (!all(marker)) notes <- c(notes, "the marker of a model is its linear predictor")
  if (!is.null(entry)) notes <- c(notes, "delayed entry: a subject is in the risk sets after its entry time")
  if (!is.null(des$w)) notes <- c(notes, "case weights: every risk-set count is a sum of weights (an extension of the cited estimators)")
  if (competing) notes <- c(notes, "competing events present: cause-specific hazard for the cases, controls free of every cause (Saha and Heagerty 2010); no concordance index")
  M <- length(sources)
  res <- .roc_id(entry, time, status, cause, unlist(values, use.names = FALSE), M, des$w, match(estimator, c("cox", "schoenfeld", "local")) - 1L,
                 if (is.null(span)) 0 else span, tau, times)
  curves <- .roc_curve_table(res, labs, times, nt)
  auc <- .roc_auc_table(res$auc, rep(NaN, M * M * nt), labs, times, level)
  if (anyNA(auc$table$auc)) notes <- c(notes, paste0("no curve where the risk set has no case or no control set, or the coefficient cannot be estimated: ",
                                                     paste(unique(paste0(auc$table$source, " at ", format(auc$table$time))[is.na(auc$table$auc)]), collapse = ", ")))
  if (!competing && anyNA(res$conc)) notes <- c(notes, paste0("no concordance index: no event time up to tau = ", format(tau), " has a weight"))
  if (anyNA(res$eauc)) notes <- c(notes, "AUC(t) is missing at some event times; the concordance index uses the other times")
  ne <- length(res$etime)
  auct <- .df(list(source = rep(labs, each = ne), time = rep(res$etime, M), auc = res$eauc, coef = res$egamma))
  conc <- if (!competing) .df(list(source = labs, tau = rep(tau, M), concordance = res$conc))
  events <- .assess_events(time, status, cause, times, des$w)
  out <- SurvXROC(model_call = cl, settings = .sx_settings(), kind = "incident", auct = auct, concordance = conc, coefficients = NULL, baseline = NULL, curves = curves, auc = auc$table, compare = auc$compare,
                  cutoffs = .roc_cutoffs(curves, opt$cutoff, opt$target, NA_real_, opt$cost), labels = labs, times = times, cause = cause, n = as.integer(n),
                  events = events, estimator = estimator, controls = "all", span = span, level = level, censoring = NULL, notes = unique(notes),
                  interval = opt$interval, B = 0L, band = NULL, validation = NULL, partial = NULL)
  if (!is.null(opt$partial)) out <- .roc_partial_add(out, opt)
  refit <- function(rr) .roc_id(entry[rr], time[rr], status[rr], cause, unlist(lapply(values, `[`, rr), use.names = FALSE), M, des$w[rr],
                                match(estimator, c("cox", "schoenfeld", "local")) - 1L, if (is.null(span)) 0 else span, tau, times, all_times = FALSE)
  .roc_bootstrap(out, refit, n, NULL, opt, NA_real_)
}

# the fitted models among the sources, for a definition that needs one value of the marker per subject
.roc_left_note <- function(oc) if (length(oc$left_out) && oc$left_out > 0L)
  paste0(oc$left_out, " subject", if (oc$left_out > 1L) "s", " with a missing value in a variable of the models left out")

.roc_marker_models <- function(sources, definition) {
  models <- sources[!vapply(sources, is.numeric, logical(1))]
  if (any(vapply(models, function(i) S7::S7_inherits(i, SurvXRisk), logical(1))))
    stop("definition = \"", definition, "\" needs one value of the marker per subject, not risks by times: give the score (for example a linear predictor) as a numeric vector", call. = FALSE)
  if (length(models)) models <- .assess_inputs(models)
  models
}

# one value of every marker per subject
.roc_values <- function(sources, models, d, cause, n, definition) {
  marker <- vapply(sources, is.numeric, logical(1))
  labs <- names(sources)
  lapply(seq_along(sources), function(k) {
    v <- if (marker[k]) sources[[k]] else .roc_score(models[[match(labs[k], labs[!marker])]], d, cause, n)
    if (is.null(v)) stop(labs[k], ": definition = \"", definition, "\" needs one value of the marker per subject; the linear predictor is taken from cox(), fg() and Cox csc() fits ",
                         "(and coxph/cph objects) with data. Give the score as a numeric vector", call. = FALSE)
    if (length(v) != n) stop(labs[k], ": the marker has ", length(v), " values but there are ", n, " subjects", call. = FALSE)
    if (any(!is.finite(v))) stop(labs[k], ": the marker has missing or infinite values; remove those subjects from the data", call. = FALSE)
    as.double(v)
  })
}

# incident cases and static controls: binary regression of the ROC curve (Cai et al. 2003)
.roc_static <- function(cl, sources, time, status, data, times, cause, level, weights, opt, tau, link, basis, degree, rho, trim) {
  models <- .roc_marker_models(sources, "static")
  if (!is.null(cause) && !identical(as.double(cause), 1)) stop("definition = \"static\" is defined for one event type: cause cannot be chosen", call. = FALSE)
  oc <- .assess_outcome(models, time, status, data)
  time <- oc$time; status <- oc$status; d <- oc$data; n <- length(time)
  if (any(status > 1L)) stop("definition = \"static\" is defined for one event type (Cai et al. 2003), but the data have competing events; use definition = \"cumulative\" or \"incident\"", call. = FALSE)
  if (length(models) && !is.null(.roc_model_entry(models[[1L]], d)))
    stop("definition = \"static\" has no version for delayed entry, with which the model was fitted; use definition = \"incident\"", call. = FALSE)
  des <- .assess_design(weights, NULL, d, n, "roc_curve")
  w <- if (is.null(des$w)) NULL else des$w
  event <- status == 1L & time <= tau
  if (!is.null(w)) event <- event & w > 0
  if (!any(event)) stop("no subject has an event up to tau: there is no case", call. = FALSE)
  control <- time > tau
  if (!is.null(w)) control <- control & w > 0
  if (!any(control)) stop("no subject is event free and under observation after tau: there is no control; choose a smaller tau", call. = FALSE)
  if (basis == "log" && any(time[event] <= 0)) stop("basis = \"log\" needs positive event times; use basis = \"linear\"", call. = FALSE)
  if (is.null(times)) times <- .sx_signif(.sx_quantile(time[event], c(0.25, 0.5, 0.75), type = 1L), 2L)
  if (!is.numeric(times) || any(!is.finite(times)) || any(times <= 0) || any(times > tau)) stop("times must be positive numbers not larger than tau", call. = FALSE)
  times <- sort(unique(as.double(times))); nt <- length(times)
  labs <- names(sources); M <- length(sources)
  values <- .roc_values(sources, models, d, 1L, n, "static")
  len <- M * nt * (n + 1L)
  r <- .roc_static_core(time, status, unlist(values, use.names = FALSE), M, w, link, basis, degree, rho, trim, tau, times)
  if (r$rc == -4L) stop("the regression model of definition = \"static\" cannot be estimated: too few distinct event times for degree = ", degree,
                        ", or a marker that separates the event times completely", call. = FALSE)
  .sx_rc(r$rc, "incident/static ROC curve")
  na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  res <- list(n = n, m = r$m, thr = r$thr, sens = na(r$sens), spec = na(r$spec), ppv = rep(NA_real_, len), npv = rep(NA_real_, len))
  curves <- .roc_curve_table(res, labs, times, nt)
  auc <- .roc_auc_table(na(r$auc), rep(NaN, M * M * nt), labs, times, level)
  ne <- r$ne; etime <- r$etime[seq_len(ne)]
  k <- unlist(lapply(seq_len(M), function(s) (s - 1L) * n + seq_len(ne)))
  auct <- .df(list(source = rep(labs, each = ne), time = rep(etime, M), auc = na(r$eauc[k]), coef = rep(NA_real_, ne * M)))
  term <- if (basis == "log") "log(time)" else "time"
  term <- c(term, paste0(term, "^", 2:3))[seq_len(degree)]
  coefficients <- .df(list(source = rep(labs, each = degree), term = rep(term, M), estimate = na(r$coef)))
  baseline <- do.call(rbind, lapply(seq_len(M), function(s) {
    thr <- sort(unique(values[[s]][if (is.null(w)) rep(TRUE, n) else w > 0]), decreasing = TRUE)
    .df(list(source = rep(labs[s], length(thr)), threshold = thr, h = r$base[(s - 1L) * n + seq_along(thr)]))
  }))
  notes <- if (opt$interval != "bootstrap") "no standard error or confidence interval is computed for definition = \"static\"; interval = \"bootstrap\" gives them" else character(0)
  notes <- c(.roc_left_note(oc), notes)
  if (!all(vapply(sources, is.numeric, logical(1)))) notes <- c(notes, "the marker of a model is its linear predictor")
  if (!is.null(w)) notes <- c(notes, "case weights: every count is a sum of weights (an extension of the cited estimator)")
  events <- .assess_events(time, status, 1L, times, des$w)
  out <- SurvXROC(model_call = cl, settings = .sx_settings(), kind = "static", auct = auct, concordance = NULL, coefficients = coefficients, baseline = baseline, curves = curves,
                  auc = auc$table, compare = auc$compare, cutoffs = .roc_cutoffs(curves, opt$cutoff, opt$target, NA_real_, opt$cost), labels = labs, times = times,
                  cause = 1L, n = as.integer(n), events = events, estimator = "regression", controls = "static", span = NULL, level = level,
                  censoring = list(tau = tau, link = link, basis = basis, degree = degree, rho = rho, trim = trim), notes = notes,
                  interval = opt$interval, B = 0L, band = NULL, validation = NULL, partial = NULL)
  if (!is.null(opt$partial)) out <- .roc_partial_add(out, opt)
  refit <- function(rr) {
    b <- .roc_static_core(time[rr], status[rr], unlist(lapply(values, `[`, rr), use.names = FALSE), M, w[rr], link, basis, degree, rho, trim, tau, times, all_times = FALSE)
    .sx_rc(b$rc, "incident/static ROC curve")
    b$sens[is.nan(b$sens)] <- NA_real_; b$spec[is.nan(b$spec)] <- NA_real_; b$auc[is.nan(b$auc)] <- NA_real_
    b$ppv <- b$npv <- rep(NA_real_, length(b$sens)); b$n <- length(rr)
    b
  }
  .roc_bootstrap(out, refit, n, NULL, opt, NA_real_)
}

.roc_static_core <- function(time, status, values, M, w, link, basis, degree, rho, trim, tau, times, all_times = TRUE) {
  n <- length(time); nt <- length(times); len <- M * nt * (n + 1L)
  .C(SX_roc_static, as.integer(n), as.double(time), as.integer(status), as.integer(M), as.double(values),
     as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w), match(link, c("probit", "logit")) - 1L,
     match(basis, c("log", "linear")) - 1L, degree, as.double(rho), as.double(trim), as.double(tau), as.integer(nt), as.double(times),
     m = integer(M * nt), thr = double(len), sens = double(len), spec = double(len), auc = double(M * nt), ne = if (all_times) 0L else -1L, etime = double(n),
     eauc = double(M * n), coef = double(M * degree), base = double(M * n), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
}

# the linear predictor of a model (NULL: it has none that is usable as a marker); cause-specific Cox models of csc() keep one
# coefficient vector per cause
.roc_score <- function(inp, d, cause, n) {
  .assess_score(inp, NULL, d, cause, n)$score
}

# entry times of a model fitted with delayed entry (NULL: none)
.roc_model_entry <- function(model, data) {
  if (is.null(data) || !S7::S7_inherits(model)) return(NULL)
  tryCatch(.sx_frame(stats::formula(model), data, entry_ok = TRUE, specials_ok = TRUE, frailty_ok = TRUE, offset_ok = TRUE)$entry,
           error = function(e) NULL)
}

.roc_id <- function(entry, time, status, cause, values, M, cw, method, span, tau, times, all_times = TRUE) {
  n <- length(time); nt <- length(times); len <- M * nt * (n + 1L)
  r <- .C(SX_roc_id, as.integer(n), as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry), as.double(time),
          as.integer(status), as.integer(cause), as.integer(M), as.double(values), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
          as.integer(method), as.double(span), as.double(tau), as.integer(nt), as.double(times),
          m = integer(M * nt), thr = double(len), sens = double(len), spec = double(len), auc = double(M * nt), gamma = double(M * nt),
          ne = if (all_times) 0L else -1L, etime = double(n), eauc = double(M * n), egamma = double(M * n), conc = double(M), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L) stop("the Cox model of the marker cannot be fitted (no variation of the marker at the event times, or no convergence)", call. = FALSE)
  if (r$rc == -2L && method > 0L) stop("span is too small for the number of event times of the cause", call. = FALSE)
  .sx_rc(r$rc, "incident/dynamic ROC curve")
  na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  k <- unlist(lapply(seq_len(M), function(s) (s - 1L) * n + seq_len(r$ne)))
  list(n = n, m = r$m, thr = r$thr, sens = na(r$sens), spec = na(r$spec), ppv = rep(NA_real_, len), npv = rep(NA_real_, len), auc = na(r$auc),
       etime = r$etime[seq_len(r$ne)], eauc = na(r$eauc[k]), egamma = na(r$egamma[k]), conc = na(r$conc))
}

.roc_criteria <- c(youden = 0L, topleft = 1L, accuracy = 2L, cost = 3L, sens = 4L, spec = 5L, sens_spec = 6L, max_min = 7L, product = 8L,
                   odds_ratio = 9L, kappa = 10L, minimax = 11L, ppv = 12L, npv = 13L, ppv_npv = 14L, proc01 = 15L, min_p = 16L)
# cut-offs from a model of the marker among cases and controls (binary outcome)
.roc_model_criteria <- c("youden_normal", "youden_boxcox", "youden_kernel", "youden_bagged")
# the estimators of the cumulative definition, in the order of the codes of the core
.roc_cumulative <- c("ipcw", "km", "nne", "recursive", "cox", "weighted")

.roc_cutoff_args <- function(cutoff, target, cost, cost_given) {
  if (is.null(cutoff)) cutoff <- character(0)
  known <- c(names(.roc_criteria), .roc_model_criteria)
  if (!is.character(cutoff) || !all(cutoff %in% known))
    stop("cutoff must be NULL or any of ", paste0("\"", known, "\"", collapse = ", "), call. = FALSE)
  need <- any(cutoff %in% c("sens", "spec", "ppv", "npv"))
  if (need && (!is.numeric(target) || length(target) != 1L || !is.finite(target) || target < 0 || target > 1))
    stop("cutoff = \"sens\", \"spec\", \"ppv\" or \"npv\" needs target, the value to reach (between 0 and 1)", call. = FALSE)
  if (!need && !is.null(target)) stop("target is used only with cutoff = \"sens\", \"spec\", \"ppv\" or \"npv\"", call. = FALSE)
  if (!"cost" %in% cutoff && cost_given) stop("cost is used only with cutoff = \"cost\"", call. = FALSE)
  if (!is.numeric(cost) || length(cost) != 1L || !is.finite(cost) || cost <= 0)
    stop("cost must be a positive number: the cost of a false negative relative to that of a false positive", call. = FALSE)
  unique(cutoff)
}

.roc_no_prevalence <- function(cutoff) {
  bad <- intersect(cutoff, c("accuracy", "cost", "kappa", "ppv", "npv", "ppv_npv", "proc01", "min_p"))
  if (length(bad)) stop("cutoff = \"", bad[1L], "\" needs the proportion of cases, which incident cases do not have; use a criterion of sensitivity and specificity alone", call. = FALSE)
}

# x as a named list of sources: numeric markers, or objects for .assess_inputs()
.roc_sources <- function(x, data) {
  column <- function(v) {
    if (is.null(data) || !all(v %in% names(data))) stop("x = '", paste(v[!v %in% names(data)], collapse = "', '"), "' is not a column of data", if (is.null(data)) " (no data was given)" else "", call. = FALSE)
    v
  }
  if (is.character(x)) { x <- stats::setNames(lapply(column(x), function(v) data[[v]]), x) }
  else if (is.numeric(x) && is.null(dim(x))) x <- list(marker = x)
  else if (is.data.frame(x) || is.matrix(x)) stop("x is a table of numbers: give one marker as a vector, several as a named list, predicted risks as risk_input(matrix, times = )", call. = FALSE)
  else if (!identical(class(x), "list")) x <- list(x)
  if (!length(x)) stop("x is empty", call. = FALSE)
  nm <- names(x); if (is.null(nm)) nm <- rep("", length(x))
  for (k in seq_along(x)) {
    v <- x[[k]]
    if (is.character(v) && length(v) == 1L) { x[[k]] <- data[[column(v)]]; if (!nzchar(nm[k])) nm[k] <- v; v <- x[[k]] }
    if (is.factor(v) || is.logical(v) || is.character(v) || is.data.frame(v) || is.matrix(v))
      stop("element ", k, " of x must be a numeric marker, a column name of data, a fitted model or a risk_input() object", call. = FALSE)
    if (!nzchar(nm[k])) nm[k] <- if (is.numeric(v)) paste0("marker ", k)
                                 else if (S7::S7_inherits(v, SurvXRisk)) { if (v@label != "risk") v@label else paste0("risk ", k) }
                                 else paste0(sub("^SurvX::", "", class(v)[1L]), if (length(x) > 1L) paste0(" ", k) else "")
  }
  if (anyDuplicated(nm)) stop("the sources need different names (name the list)", call. = FALSE)
  names(x) <- nm
  x
}

.assess_design_notes_roc <- function(des, estimator, interval) {
  c(if (!is.null(des$w)) paste0("case weights: the estimates are those of the data set in which subject i is repeated weight i times (an extension of the cited estimators)"),
    if (!is.null(des$cl)) {
      if (interval == "bootstrap") paste0("clusters: ", .sx_reduce("max", des$cl) + 1L, " clusters, resampled whole")
      else if (estimator != "ipcw" || interval == "none") "clusters have no effect without a standard error"
      else paste0("clusters: ", .sx_reduce("max", des$cl) + 1L, " clusters; standard errors use influence functions summed within clusters (an extension)")
    })
}

# values: pred[(r * nt + j) * n + i]
.roc_cd <- function(time, status, cause, values, M, times, estimator, span, controls, W, cw, cl, cens, influence = FALSE) {
  n <- length(time); nt <- length(times); len <- M * nt * (n + 1L)
  r <- .C(SX_roc_cd, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.integer(M), as.double(values),
          as.integer(nt), as.double(times), as.integer(estimator), as.double(span), as.integer(controls),
          as.integer(!is.null(W)), if (is.null(W)) double(1) else as.double(W), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl),
          as.integer(if (is.null(cens)) 0L else cens$type), as.integer(if (is.null(cens$X)) 0L else ncol(cens$X)), if (is.null(cens$X)) double(1) else .rm(cens$X),
          as.integer(!is.null(cens$strata)), if (is.null(cens$strata)) integer(1) else as.integer(cens$strata),
          m = integer(M * nt), thr = double(len), sens = double(len), spec = double(len), ppv = double(len), npv = double(len),
          auc = double(M * nt), cov = double(M * M * nt), as.integer(influence), aif = double(if (influence) n * M * nt else 1L),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "ROC curve")
  na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  list(n = n, m = r$m, thr = r$thr, sens = na(r$sens), spec = na(r$spec), ppv = na(r$ppv), npv = na(r$npv), auc = na(r$auc), cov = r$cov, aif = if (influence) r$aif)
}

.roc_curve_table <- function(res, labs, times, nt) {
  M <- length(labs); n <- res$n
  rows <- unlist(lapply(seq_len(M), function(r) lapply(seq_len(nt), function(j) {
    slot <- (r - 1L) * nt + j
    if (res$m[slot] < 1L) return(NULL)
    k <- (slot - 1L) * (n + 1L) + seq_len(res$m[slot])
    .df(list(source = rep(labs[r], length(k)), time = rep(times[j], length(k)), threshold = res$thr[k], sensitivity = res$sens[k],
             specificity = res$spec[k], ppv = res$ppv[k], npv = res$npv[k]))
  })), recursive = FALSE)
  out <- do.call(rbind, rows)
  if (is.null(out)) stop("no curve can be computed: at every time there is no case or no control", call. = FALSE)
  out
}

# standard errors, intervals and paired differences per time; auc[(r, j)], cov[(j, r, s)]
.roc_auc_table <- function(auc, cov, labs, times, level) {
  M <- length(labs); nt <- length(times)
  z <- .sx_qnorm(.sx_upper_prob(level))
  pairs <- if (M > 1L) utils::combn(M, 2L) else matrix(0L, 2L, 0L)
  tab <- vector("list", nt); cmp <- vector("list", nt)
  for (j in seq_len(nt)) {
    a <- auc[(seq_len(M) - 1L) * nt + j]
    v <- cov[(j - 1L) * M * M + seq_len(M * M)]
    r <- .C(SX_roc_contrast, as.integer(M), as.double(a), as.double(v), as.double(z), ci = double(3L * M), cmp = double(max(1L, 5L * ncol(pairs))),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "AUC intervals")
    ci <- matrix(r$ci, 3L); ci[is.nan(ci)] <- NA_real_
    tab[[j]] <- .df(list(source = labs, time = rep(times[j], M), auc = a, se = ci[1L, ], lower = ci[2L, ], upper = ci[3L, ]))
    if (M > 1L) {
      q <- matrix(r$cmp, 5L); q[is.nan(q)] <- NA_real_
      cmp[[j]] <- .df(list(time = rep(times[j], ncol(pairs)), source1 = labs[pairs[1L, ]], source2 = labs[pairs[2L, ]], diff = q[1L, ],
                           se = q[2L, ], lower = q[3L, ], upper = q[4L, ], p = q[5L, ]))
    }
  }
  tab <- do.call(rbind, tab)
  tab <- tab[order(match(tab$source, labs), tab$time), , drop = FALSE]
  rownames(tab) <- NULL
  list(table = tab, compare = if (M > 1L) do.call(rbind, cmp))
}

# the chosen point of every curve; prevalence: that of the binary outcome, or NULL (from the predictive values of the curve)
.roc_cutoffs <- function(curves, cutoff, target, prevalence, cost = 1, counts = c(0, 0), eps = 0) {
  cutoff <- setdiff(cutoff, .roc_model_criteria)
  if (!length(cutoff)) return(NULL)
  key <- paste(curves$source, curves$time)
  rows <- list()
  for (g in unique(key)) {
    cv <- curves[key == g, , drop = FALSE]
    p <- .roc_prevalence(cv$ppv, cv$npv, prevalence)
    for (cr in cutoff) {
      i <- .roc_pick(cv$sensitivity, cv$specificity, cr, p, cost, target, counts, eps)
      rows[[length(rows) + 1L]] <- .df(list(source = cv$source[1L], time = cv$time[1L], criterion = cr, threshold = cv$threshold[i],
                                            sensitivity = cv$sensitivity[i], specificity = cv$specificity[i], ppv = cv$ppv[i], npv = cv$npv[i]))
    }
  }
  do.call(rbind, rows)
}

# the proportion of cases among cases and controls: ppv when everyone is positive, npv when no one is. NA: no prevalence
# (incident cases); it is used by the criteria "accuracy" and "cost" only
.roc_prevalence <- function(ppv, npv, prevalence) {
  if (!is.null(prevalence)) return(prevalence)
  a <- ppv[length(ppv)]; b <- npv[1L]
  .sx_ew("div", a, .sx_ew("add", a, b))
}

# position of the chosen point on one curve (NA: none)
.roc_pick <- function(sens, spec, criterion, p, cost, target, counts = c(0, 0), eps = 0, value = FALSE) {
  r <- .C(SX_roc_cutoff, length(sens), as.double(sens), as.double(spec), as.integer(.roc_criteria[[criterion]]),
          as.double(c(if (is.na(p)) 0 else p, cost, if (is.null(target)) 0 else target, counts, eps)), index = integer(1), value = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "cut-off")
  i <- if (r$index >= 0L) r$index + 1L else NA_integer_
  if (value) list(index = i, value = r$value) else i
}

# sensitivity of one curve on a grid of specificities
.roc_at_spec <- function(sens, spec, grid) {
  r <- .C(SX_roc_at_spec, length(sens), as.double(sens), as.double(spec), length(grid), as.double(grid), out = double(length(grid)),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "ROC band")
  r$out[is.nan(r$out)] <- NA_real_
  r$out
}

# partial area of one curve over the range of opt$partial: the area and its standardised value (McClish 1989); NA when the
# curve is not available at every point
.roc_partial <- function(sens, spec, partial) {
  if (!length(sens) || anyNA(sens) || anyNA(spec)) return(c(NA_real_, NA_real_))
  r <- .C(SX_roc_partial, length(sens), as.double(sens), as.double(spec), match(partial$focus, c("specificity", "sensitivity")) - 1L,
          as.double(partial$lo), as.double(partial$hi), out = double(2L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "partial area")
  r$out
}

# one row per source (binary) or per source and time
.roc_partial_add <- function(x, opt) {
  binary <- x@kind == "binary"
  key <- function(source, time) if (binary) source else paste(source, match(time, x@times), sep = "\r")
  ck <- key(x@curves$source, x@curves$time)
  a <- x@auc
  ak <- key(a$source, a$time)
  pa <- vapply(ak, function(s) { cv <- x@curves[ck == s, , drop = FALSE]; .roc_partial(cv$sensitivity, cv$specificity, opt$partial) }, numeric(2L))
  a$pauc <- unname(pa[1L, ]); a$pauc_std <- unname(pa[2L, ])
  x@auc <- a
  if (!is.null(x@compare)) {
    m <- x@compare
    m$pauc_diff <- .sx_ew("sub", a$pauc[match(key(m$source1, m$time), ak)], a$pauc[match(key(m$source2, m$time), ak)])
    x@compare <- m
  }
  x@partial <- opt$partial
  if (any(a$pauc_std < 0.5, na.rm = TRUE)) x@notes <- c(x@notes, "a partial area is below that of the chance line: its standardised value is below 0.5, outside the bounds of McClish (1989)")
  if (!binary) x@notes <- c(x@notes, "the partial area of a time-dependent curve is that of McClish (1989) applied to the curve at each time (an extension)")
  if (opt$interval != "bootstrap" && !(opt$smooth == "kernel" && opt$interval == "if")) x@notes <- c(x@notes, "no standard error or confidence interval is computed for the partial area; interval = \"bootstrap\" gives them")
  x
}

# simultaneous bands of AUC(t) and of the paired differences over the times (Blanche et al. 2013, sec. 3.7)
.roc_simband <- function(x, aif, n, cl, opt) {
  labs <- x@labels; M <- length(labs); nt <- length(x@times); S <- M * (M + 1L) / 2
  a <- x@auc
  est <- rep(NA_real_, M * nt)
  cell <- (match(a$source, labs) - 1L) * nt + match(a$time, x@times)
  est[cell] <- a$auc
  r <- .with_seed(opt$boot$seed, .C(SX_roc_simband, as.integer(n), as.integer(M), as.integer(nt), as.double(aif), as.integer(!is.null(cl)),
                  if (is.null(cl)) integer(1) else as.integer(cl), as.double(est), as.double(x@level), as.integer(opt$boot$B),
                  lower = double(S * nt), upper = double(S * nt), crit = double(S), rc = integer(1), use_r = as.integer(!.seed_core(opt$boot$seed)),
                  seed = as.double(opt$boot$seed), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(r$rc, "simultaneous band")
  na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  a$band_lower <- na(r$lower[cell]); a$band_upper <- na(r$upper[cell])
  x@auc <- a
  if (!is.null(x@compare)) {
    m <- x@compare
    pairs <- utils::combn(M, 2L)
    q <- match(paste(m$source1, m$source2, sep = "\r"), paste(labs[pairs[1L, ]], labs[pairs[2L, ]], sep = "\r"))
    k <- (M + q - 1L) * nt + match(m$time, x@times)
    m$band_lower <- na(r$lower[k]); m$band_upper <- na(r$upper[k])
    x@compare <- m
  }
  x@B <- opt$boot$B
  x@notes <- c(x@notes, paste0("simultaneous ", .pct(x@level), " band of AUC(t) over the ", nt, " times from ", opt$boot$B, " multiplier draws (Blanche et al. 2013)",
                               if (!is.null(cl)) "; one multiplier per cluster (an extension)" else ""))
  x
}

# Percentile bootstrap (subjects, or whole clusters, drawn with replacement) of the AUCs, of their differences, of the chosen
# cut-offs (Fluss et al. 2005) and of the curve at fixed false positive rates (pointwise band; Saha & Heagerty 2010, sec. 5).
# refit(rr) returns the estimate of the sample of the subjects rr, with one slot per source and time as the full data.
.roc_bootstrap <- function(x, refit, n, cl, opt, prevalence) {
  if (opt$interval == "none") {
    x@auc$se <- x@auc$lower <- x@auc$upper <- rep(NA_real_, nrow(x@auc))
    if (!is.null(x@compare)) x@compare$se <- x@compare$lower <- x@compare$upper <- x@compare$p <- rep(NA_real_, nrow(x@compare))
  }
  if (is.null(opt$boot)) return(x)
  B <- opt$boot$B
  labs <- x@labels; M <- length(labs); binary <- x@kind == "binary"
  times <- if (binary) NA_real_ else x@times; nt <- length(times)
  units <- .assess_units(cl, NULL, n)
  draws <- .sx_resample(length(units), B, opt$boot$seed)
  cuts <- opt$cutoff; K <- length(cuts)
  banded <- opt$band == "pointwise"
  fpr <- .sx_ew("div", 0:100, 100); spg <- .sx_ew("complement", fpr); ng <- length(fpr)
  auc_b <- matrix(NA_real_, M * nt, B)
  thr_b <- sens_b <- spec_b <- array(NA_real_, c(K, M * nt, B))
  band_b <- if (banded) array(NA_real_, c(ng, M * nt, B))
  parted <- !is.null(opt$partial) && opt$interval == "bootstrap"
  pauc_b <- std_b <- if (parted) matrix(NA_real_, M * nt, B)
  for (b in seq_len(B)) {
    rr <- unlist(units[draws[b, ]], use.names = FALSE)
    res <- tryCatch(suppressWarnings(refit(rr)), error = function(e) NULL)
    if (is.null(res)) next
    auc_b[, b] <- res$auc
    if (!K && !banded && !parted) next
    for (slot in seq_len(M * nt)) {
      if (res$m[slot] < 1L) next
      k <- (slot - 1L) * (res$n + 1L) + seq_len(res$m[slot])
      sens <- res$sens[k]; spec <- res$spec[k]
      if (anyNA(sens) || anyNA(spec)) next
      if (parted) { pa <- .roc_partial(sens, spec, opt$partial); pauc_b[slot, b] <- pa[1L]; std_b[slot, b] <- pa[2L] }
      if (K) {
        p <- if (is.null(res$prevalence)) .roc_prevalence(res$ppv[k], res$npv[k], prevalence) else res$prevalence
        for (q in seq_len(K)) {
          if (cuts[q] %in% c("accuracy", "cost") && is.na(p)) next
          if (cuts[q] %in% .roc_model_criteria && cuts[q] != "youden_bagged") next
          i <- .roc_pick(sens, spec, if (cuts[q] == "youden_bagged") "youden" else cuts[q], p, opt$cost, opt$target,
                         if (is.null(res$counts)) c(0, 0) else res$counts, opt$eps)
          thr_b[q, slot, b] <- res$thr[k][i]; sens_b[q, slot, b] <- sens[i]; spec_b[q, slot, b] <- spec[i]
        }
      }
      if (banded) band_b[, slot, b] <- .roc_at_spec(sens, spec, spg)
    }
  }
  nfail <- sum(.sx_ew("lt", colSums(is.finite(auc_b)), M * nt))
  summ <- function(draws, cells) .sx_boot_summary(draws, B, cells, x@level, finite_only = TRUE)
  cell_of <- function(source, time) (match(source, labs) - 1L) * nt + if (binary) 1L else match(time, times)
  short <- FALSE
  if (opt$interval == "bootstrap") {
    s <- summ(auc_b, M * nt)
    a <- x@auc
    i <- cell_of(a$source, a$time)
    ok <- is.finite(a$auc)
    a$se <- ifelse(ok, s$sd[i], NA_real_); a$lower <- ifelse(ok, s$lower[i], NA_real_); a$upper <- ifelse(ok, s$upper[i], NA_real_)
    short <- any(ok & !is.finite(a$se))
    x@auc <- a
    if (!is.null(x@compare)) {
      m <- x@compare
      i1 <- cell_of(m$source1, m$time); i2 <- cell_of(m$source2, m$time)
      D <- matrix(.sx_ew("sub", auc_b[i1, , drop = FALSE], auc_b[i2, , drop = FALSE]), nrow(m), B)
      sm <- summ(D, nrow(m))
      ok <- is.finite(m$diff)
      m$se <- ifelse(ok, sm$sd, NA_real_); m$lower <- ifelse(ok, sm$lower, NA_real_); m$upper <- ifelse(ok, sm$upper, NA_real_)
      p <- rep(NA_real_, nrow(m)); use <- which(is.finite(m$se) & m$se > 0)
      if (length(use)) p[use] <- .sx_ew("pvalue", m$diff[use], m$se[use])
      m$p <- p
      x@compare <- m
    }
    if (parted) {
      a <- x@auc
      i <- cell_of(a$source, a$time)
      sm <- summ(pauc_b, M * nt); ss <- summ(std_b, M * nt)
      a$pauc_se <- sm$sd[i]; a$pauc_lower <- sm$lower[i]; a$pauc_upper <- sm$upper[i]
      a$pauc_std_lower <- ss$lower[i]; a$pauc_std_upper <- ss$upper[i]
      x@auc <- a
      if (!is.null(x@compare)) {
        m <- x@compare
        D <- matrix(.sx_ew("sub", pauc_b[cell_of(m$source1, m$time), , drop = FALSE], pauc_b[cell_of(m$source2, m$time), , drop = FALSE]), nrow(m), B)
        sm <- summ(D, nrow(m))
        m$pauc_se <- sm$sd; m$pauc_lower <- sm$lower; m$pauc_upper <- sm$upper
        p <- rep(NA_real_, nrow(m)); use <- which(is.finite(m$pauc_se) & m$pauc_se > 0)
        if (length(use)) p[use] <- .sx_ew("pvalue", m$pauc_diff[use], m$pauc_se[use])
        m$pauc_p <- p
        x@compare <- m
      }
    }
    if (K && !is.null(x@cutoffs)) {
      k <- x@cutoffs
      cell <- (cell_of(k$source, k$time) - 1L) * K + match(k$criterion, cuts)
      for (v in list(list("threshold", thr_b), list("sensitivity", sens_b), list("specificity", spec_b))) {
        sm <- summ(matrix(v[[2L]], K * M * nt, B), K * M * nt)
        ok <- is.finite(k[[v[[1L]]]]) | k$criterion == "youden_bagged"
        k[[paste0(v[[1L]], "_lower")]] <- ifelse(ok, sm$lower[cell], NA_real_)
        k[[paste0(v[[1L]], "_upper")]] <- ifelse(ok, sm$upper[cell], NA_real_)
      }
      x@cutoffs <- k
    }
  }
  if (K && "youden_bagged" %in% cuts && !is.null(x@cutoffs)) {
    k <- x@cutoffs
    q <- match("youden_bagged", cuts)
    for (i in which(k$criterion == "youden_bagged")) {
      slot <- cell_of(k$source[i], k$time[i])
      v <- thr_b[q, slot, ]; v <- v[is.finite(v)]
      k$threshold[i] <- if (length(v)) .sx_reduce("mean", v) else NA_real_
    }
    x@cutoffs <- k
  }
  if (banded) {
    sm <- summ(matrix(band_b, ng * M * nt, B), ng * M * nt)
    rows <- list()
    for (s in seq_len(M)) for (j in seq_len(nt)) {
      slot <- (s - 1L) * nt + j
      here <- x@curves$source == labs[s]
      if (!binary) here <- here & x@curves$time == times[j]
      if (!any(here)) next
      k <- (slot - 1L) * ng + seq_len(ng)
      rows[[length(rows) + 1L]] <- .df(list(source = rep(labs[s], ng), time = rep(times[j], ng), fpr = fpr, lower = sm$lower[k], upper = sm$upper[k]))
    }
    x@band <- do.call(rbind, rows)
  }
  x@B <- B
  what <- c(if (opt$interval == "bootstrap") "standard errors and percentile intervals", if (banded) "pointwise band of the curve")
  x@notes <- c(x@notes, paste0(paste(what, collapse = " and "), " from ", B, " bootstrap samples of the ", if (is.null(cl)) "subjects" else "clusters"),
               if (nfail) paste0(nfail, " of ", B, " bootstrap samples gave no estimate at some time (no case, no control or no fit) and were left out there"),
               if (short) "too few bootstrap samples gave an estimate at some time: its interval is missing")
  x
}

.roc_binary <- function(cl, sources, outcome, data, weights, cluster, level, opt) {
  y <- .sx_binary_outcome(outcome, data)$y
  n <- length(y); labs <- names(sources); M <- length(sources)
  for (k in seq_len(M)) {
    if (length(sources[[k]]) != n) stop(labs[k], ": the marker has ", length(sources[[k]]), " values but the outcome has ", n, call. = FALSE)
    if (any(!is.finite(sources[[k]]))) stop(labs[k], ": the marker has missing or infinite values", call. = FALSE)
  }
  des <- .assess_design(weights, cluster, data, n, "roc_curve")
  pos <- if (is.null(des$w)) y == 1L else y == 1L & des$w > 0
  neg <- if (is.null(des$w)) y == 0L else y == 0L & des$w > 0
  if (!any(pos) || !any(neg)) stop("the outcome needs at least one case and one control", call. = FALSE)
  x <- unlist(lapply(sources, as.double), use.names = FALSE)
  if (opt$smooth != "none") return(.roc_binary_smooth(cl, sources, y, x, n, M, des, level, opt))
  r <- .roc_binary_core(y, x, M, des$w, des$cl)
  .sx_rc(r$rc, "ROC curve")
  # the predictive values: a binary outcome is an uncensored outcome observed at one time (cases at time 1, controls after time 2)
  pv <- .roc_cd(ifelse(y == 1L, 1, 3), y, 1L, x, M, 2, 0L, 0, 0L, NULL, des$w, NULL, NULL)
  curves <- .roc_curve_table(pv, labs, NA_real_, 1L)
  a <- r$auc; a[is.nan(a)] <- NA_real_
  auc <- .roc_auc_table(a, r$cov, labs, NA_real_, level)
  prevalence <- pv$ppv[pv$m[1L]]
  notes <- .assess_design_notes_roc(des, "ipcw", opt$interval)
  counts <- if (is.null(des$w)) c(sum(y), n - sum(y)) else c(.sx_reduce("sum", des$w[y == 1L]), .sx_reduce("sum", des$w[y == 0L]))
  out <- SurvXROC(model_call = cl, settings = .sx_settings(), kind = "binary", auct = NULL, concordance = NULL, coefficients = NULL, baseline = NULL, curves = curves, auc = auc$table, compare = auc$compare,
                  cutoffs = .roc_cutoffs(curves, opt$cutoff, opt$target, prevalence, opt$cost, counts, opt$eps), labels = labs, times = numeric(0), cause = 1L, n = as.integer(n),
                  events = sum(y), estimator = "empirical", controls = "all", span = NULL, level = level, censoring = NULL, notes = as.character(notes),
                  interval = opt$interval, B = 0L, band = NULL, validation = NULL, partial = NULL,
                  data = list(y = y, x = matrix(x, n, M), w = des$w, cluster = des$cl))
  if (!is.null(opt$partial)) out <- .roc_partial_add(out, opt)
  xm <- matrix(x, n, M)
  out <- .roc_extra_cutoffs(out, y, xm, prevalence, opt)
  if (!is.null(opt$perm)) out <- .roc_venk_pairs(out, y, xm, opt$perm)
  # the empirical curves and areas of each sample, with the share of the cases (needed by "accuracy" and "cost")
  refit <- function(rr) {
    w <- des$w[rr]; yr <- y[rr]
    b <- .roc_binary_core(yr, as.double(xm[rr, , drop = FALSE]), M, w, NULL)
    .sx_rc(b$rc, "ROC curve")
    total <- if (is.null(w)) length(yr) else .sx_reduce("sum", w)
    cases <- if (is.null(w)) .sx_reduce("sum", yr) else .sx_reduce("sum", w[yr == 1L])
    c(b[c("m", "thr", "sens", "spec", "auc")], list(n = length(yr), prevalence = .sx_ew("div", cases, total), counts = c(cases, .sx_ew("sub", total, cases))))
  }
  out <- .roc_bootstrap(out, refit, n, des$cl, opt, NULL)
  .roc_bagged(out, y, xm, des$w)
}

# smoothed curves of a binary outcome: binormal by maximum likelihood (Metz et al. 1998) or kernel (Zou et al. 1997). The same
# layout as .roc_binary_core(), with a longer slot per source; fail: the first source without an estimate and its code
.roc_smooth_core <- function(y, x, M, smooth, adjust, level) {
  n <- length(y); cap <- 5200L
  thr <- sens <- spec <- ppv <- npv <- double(M * cap)
  m <- integer(M); par <- matrix(NA_real_, 8L, M)
  for (s in seq_len(M)) {
    r <- .C(SX_roc_smooth, as.integer(n), as.integer(y), as.double(x[(s - 1L) * n + seq_len(n)]), match(smooth, c("binormal", "kernel")), as.double(adjust),
            as.double(level), cap, m = integer(1), thr = double(cap), sens = double(cap), spec = double(cap), ppv = double(cap), npv = double(cap),
            par = double(8L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    if (r$rc != 0L) return(list(fail = s, rc = r$rc))
    k <- (s - 1L) * cap + seq_len(cap)
    thr[k] <- r$thr; sens[k] <- r$sens; spec[k] <- r$spec; ppv[k] <- r$ppv; npv[k] <- r$npv
    m[s] <- r$m; par[, s] <- r$par
  }
  na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  par <- na(par)
  list(fail = 0L, n = cap - 1L, m = m, thr = na(thr), sens = sens, spec = spec, ppv = na(ppv), npv = na(npv), auc = par[1L, ], par = par)
}

.roc_smooth_stop <- function(r, label, smooth) {
  why <- switch(as.character(r$rc),
                "-4" = "the binormal maximum likelihood estimate does not exist or was not reached (complete separation of cases and controls, too few distinct values, or a curve that runs to the corner of the plot); use smooth = \"none\" or \"kernel\"",
                "-5" = "a kernel estimate needs at least two different values among the cases and among the controls",
                "-3" = "the outcome needs at least one case and one control",
                paste("internal error code", r$rc))
  stop("smooth = \"", smooth, "\", ", label, ": ", why, call. = FALSE)
}

.roc_binary_smooth <- function(cl, sources, y, x, n, M, des, level, opt) {
  labs <- names(sources); smooth <- opt$smooth
  r <- .roc_smooth_core(y, x, M, smooth, opt$adjust, level)
  if (r$fail > 0L) .roc_smooth_stop(r, labs[r$fail], smooth)
  curves <- .roc_curve_table(r, labs, NA_real_, 1L)
  auc <- .roc_auc_table(r$auc, double(M * M), labs, NA_real_, level)
  auc$table$se <- r$par[2L, ]; auc$table$lower <- r$par[3L, ]; auc$table$upper <- r$par[4L, ]
  if (!is.null(auc$compare)) auc$compare$se <- auc$compare$lower <- auc$compare$upper <- auc$compare$p <- rep(NA_real_, nrow(auc$compare))
  # the empirical curves, for the plot and as a check of the fit
  e <- .roc_binary_core(y, x, M, NULL, NULL)
  .sx_rc(e$rc, "ROC curve")
  empirical <- do.call(rbind, lapply(seq_len(M), function(s) {
    k <- (s - 1L) * (n + 1L) + seq_len(e$m[s])
    .df(list(source = rep(labs[s], length(k)), sensitivity = e$sens[k], specificity = e$spec[k]))
  }))
  table <- if (smooth == "binormal") .df(list(source = labs, a = r$par[5L, ], a_se = r$par[7L, ], b = r$par[6L, ], b_se = r$par[8L, ], empirical_auc = e$auc))
           else .df(list(source = labs, bandwidth_controls = r$par[5L, ], bandwidth_cases = r$par[6L, ], empirical_auc = e$auc))
  prevalence <- .sx_ew("div", sum(y), n)
  notes <- if (smooth == "binormal") c("binormal curves by maximum likelihood (Metz et al. 1998): the model holds after some increasing transformation of the predictor; a cut-off has no value on the scale of the predictor",
                                       if (opt$interval == "if") "standard errors of the area: inverse of the expected information and the delta method")
           else c(paste0("kernel-smoothed curves, biweight kernel, bandwidth 0.9 min(SD, IQR/1.34) n^(-1/5) of each group",
                         if (opt$adjust != 1) paste0(" times ", format(opt$adjust)), " (Zou et al. 1997)"),
                  "the kernel area can lie below the empirical area for a skewed predictor (Zou et al. 1997, sec. 7): compare the two, or transform the predictor first",
                  if (opt$interval == "if") "standard error of the area: that of the empirical area (DeLong et al. 1988), interval on the scale -log(1 - AUC) (Zou et al. 1997)")
  if (M > 1L && opt$interval != "bootstrap") notes <- c(notes, "no standard error or test is computed for the difference of smoothed areas; interval = \"bootstrap\" gives them")
  if (!is.null(des$cl) && opt$interval != "bootstrap") notes <- c(notes, "clustered data: no standard error is computed; interval = \"bootstrap\" resamples whole clusters")
  cuts <- .roc_cutoffs(curves, opt$cutoff, opt$target, prevalence, opt$cost)
  xm <- matrix(x, n, M)
  if (!is.null(opt$thresholds)) {
    given <- do.call(rbind, lapply(seq_len(M), function(s) {
      q <- .roc_kernel_points(y, xm[, s], opt$adjust, level, opt$thresholds)
      .df(list(source = rep(labs[s], ncol(q)), time = rep(NA_real_, ncol(q)), criterion = rep("threshold", ncol(q)), threshold = opt$thresholds,
               sensitivity = q[1L, ], specificity = q[2L, ], ppv = q[3L, ], npv = q[4L, ]))
    }))
    cuts <- rbind(cuts, given)
  }
  out <- SurvXROC(model_call = cl, settings = .sx_settings(), kind = "binary", auct = NULL, concordance = NULL, coefficients = NULL, baseline = NULL, curves = curves, auc = auc$table, compare = auc$compare,
                  cutoffs = cuts, labels = labs, times = numeric(0), cause = 1L, n = as.integer(n),
                  events = sum(y), estimator = smooth, controls = "all", span = NULL, level = level, censoring = NULL, notes = notes,
                  interval = opt$interval, B = 0L, band = NULL, validation = NULL, partial = NULL, smooth = list(method = smooth, adjust = opt$adjust, table = table),
                  empirical = empirical, data = list(y = y, x = matrix(x, n, M), w = des$w, cluster = des$cl))
  if (!is.null(opt$partial)) out <- .roc_partial_add(out, opt)
  refit <- function(rr) {
    yr <- y[rr]
    b <- .roc_smooth_core(yr, as.double(xm[rr, , drop = FALSE]), M, smooth, opt$adjust, level)
    if (b$fail > 0L) stop("no estimate", call. = FALSE)
    c(b[c("m", "thr", "sens", "spec", "auc", "n")], list(prevalence = .sx_ew("div", sum(yr), length(yr))))
  }
  out <- .roc_bootstrap(out, refit, n, des$cl, opt, NULL)
  if (smooth == "kernel" && is.null(des$cl) && opt$interval != "none") out <- .roc_kernel_intervals(out, y, xm, opt)
  out
}

# the intervals of the kernel curve from the formulas of Zou et al. (1997): confidence rectangles at the thresholds, and, with
# the analytic intervals, the pointwise band (eq. 4-6) and the interval of the partial area (eq. 8)
.roc_kernel_intervals <- function(x, y, xm, opt) {
  labs <- x@labels; own <- opt$interval == "if"
  k <- x@cutoffs
  rows <- if (is.null(k)) integer(0) else if (own) seq_len(nrow(k)) else which(k$criterion == "threshold")
  if (length(rows)) {
    cols <- c("sensitivity_lower", "sensitivity_upper", "specificity_lower", "specificity_upper")
    for (v in cols) if (is.null(k[[v]])) k[[v]] <- rep(NA_real_, nrow(k))
    for (s in seq_along(labs)) {
      i <- rows[k$source[rows] == labs[s] & !is.na(k$threshold[rows])]
      if (!length(i)) next
      q <- .roc_kernel_points(y, xm[, s], opt$adjust, x@level, k$threshold[i])
      for (c in 1:4) k[[cols[c]]][i] <- q[4L + c, ]
    }
    x@cutoffs <- k
    x@notes <- c(x@notes, paste0("confidence rectangles of (1 - specificity, sensitivity) at a threshold (Zou et al. 1997): each side is a ", .pct(x@level),
                                 " interval, so the rectangle has a lower coverage (about its square); a threshold chosen from the data is taken as fixed"))
  }
  if (opt$band == "analytic") {
    fpr <- .sx_ew("div", 0:100, 100)
    x@band <- do.call(rbind, lapply(seq_along(labs), function(s) {
      r <- .C(SX_roc_kernel_band, length(y), as.integer(y), as.double(xm[, s]), as.double(opt$adjust), as.double(x@level), length(fpr), as.double(fpr),
              sens = double(length(fpr)), lower = double(length(fpr)), upper = double(length(fpr)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      .sx_rc(r$rc, "ROC band")
      na <- function(v) { v[is.nan(v)] <- NA_real_; v }
      .df(list(source = rep(labs[s], length(fpr)), time = rep(NA_real_, length(fpr)), fpr = fpr, lower = na(r$lower), upper = na(r$upper)))
    }))
    x@notes <- c(x@notes, paste0("pointwise ", .pct(x@level), " band: the vertical intervals of Zou et al. (1997), none where the smoothed sensitivity is 0 or 1; they are unreliable near the corners"))
  }
  if (own && !is.null(x@partial)) {
    a <- x@auc
    q <- vapply(seq_len(nrow(a)), function(i) {
      if (is.na(a$pauc[i])) return(rep(NA_real_, 5L))
      r <- .C(SX_roc_kernel_partial, length(y), as.integer(y), as.double(xm[, match(a$source[i], labs)]), as.double(opt$adjust), as.double(x@level),
              match(x@partial$focus, c("specificity", "sensitivity")) - 1L, as.double(x@partial$lo), as.double(x@partial$hi), as.double(a$pauc[i]),
              out = double(5L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      .sx_rc(r$rc, "partial area")
      r$out
    }, numeric(5L))
    q[is.nan(q)] <- NA_real_
    a$pauc_se <- q[1L, ]; a$pauc_lower <- q[2L, ]; a$pauc_upper <- q[3L, ]; a$pauc_std_lower <- q[4L, ]; a$pauc_std_upper <- q[5L, ]
    x@auc <- a
    x@notes <- c(x@notes, "standard error and interval of the partial area: the variance of Zou et al. (1997) on the scale -log(width - area)")
  }
  x
}

# sensitivity, specificity, ppv, npv and the four limits (rows) of the kernel curve at thresholds (columns)
.roc_kernel_points <- function(y, x, adjust, level, thresholds) {
  r <- .C(SX_roc_kernel_points, length(y), as.integer(y), as.double(x), as.double(adjust), as.double(level), length(thresholds), as.double(thresholds),
          out = double(8L * length(thresholds)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "ROC curve")
  r$out[is.nan(r$out)] <- NA_real_
  matrix(r$out, 8L)
}

.roc_binary_core <- function(y, x, M, w, cl) {
  n <- length(y)
  .C(SX_roc_binary, as.integer(n), as.integer(y), as.integer(M), as.double(x), as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
     as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), m = integer(M), thr = double(M * (n + 1L)),
     sens = double(M * (n + 1L)), spec = double(M * (n + 1L)), auc = double(M), cov = double(M * M), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
}

# ---------------------------------------------------------------------------- the class and its methods
SurvXROC <- S7::new_class("SurvXROC", package = "SurvX",
  properties = list(settings = S7::class_any, model_call = S7::class_any, kind = S7::class_character, curves = S7::class_data.frame, auc = S7::class_data.frame,
                    compare = S7::class_any, cutoffs = S7::class_any, labels = S7::class_character, times = S7::class_numeric,
                    cause = S7::class_integer, n = S7::class_integer, events = S7::class_numeric, estimator = S7::class_character,
                    controls = S7::class_character, span = S7::class_any, level = S7::class_numeric, censoring = S7::class_any,
                    notes = S7::class_character, auct = S7::class_any, concordance = S7::class_any, coefficients = S7::class_any,
                    baseline = S7::class_any, interval = S7::class_character, B = S7::class_integer, band = S7::class_any, validation = S7::class_any, partial = S7::class_any,
                    smooth = S7::class_any, empirical = S7::class_any, data = S7::class_any))

.roc_estimator_name <- function(e) switch(e, ipcw = "inverse probability of censoring weighting", km = "Kaplan-Meier", nne = "nearest neighbour",
                                          recursive = "recursive estimator", weighted = "weighting of the censored subjects", cox = "Cox model", schoenfeld = "smoothed Schoenfeld residuals", local = "local partial likelihood",
                                          regression = "binary regression of the ROC curve",
                                          binormal = "binormal maximum likelihood", kernel = "kernel smoothing", "empirical")

# cases and controls of a time-dependent analysis, in words
.roc_design_name <- function(x) switch(x@kind, incident = "incident cases, dynamic controls", static = "incident cases, static controls",
                                       "cumulative cases, dynamic controls")
# the definitions without predictive values, with AUC(t) at every event time
.roc_incidentlike <- function(x) x@kind %in% c("incident", "static")
# whether confidence intervals are printed
.roc_has_ci <- function(x) !.roc_incidentlike(x) && x@interval != "none" || any(is.finite(x@auc$lower))

.roc_lines <- function(x) {
  bin <- x@kind == "binary"
  head <- if (bin) paste0("ROC analysis of a binary outcome: ", x@n, " subjects, ", x@events, " cases")
          else paste0("Time-dependent ROC analysis (", .roc_design_name(x), "), cause ", x@cause, ": ", x@n, " subjects")
  out <- c(head, if (!bin) c(paste0("  Estimator: ", .roc_estimator_name(x@estimator), if (!is.null(x@span)) paste0(", span ", format(x@span))),
                             paste0("  Times: ", paste(format(x@times), collapse = ", "), "   subjects with the cause by each time: ", paste(format(x@events), collapse = ", "))), "")
  lv <- .pct(x@level)
  a <- x@auc
  d <- data.frame(source = a$source, stringsAsFactors = FALSE)
  if (!bin) d$time <- format(a$time)
  d$AUC <- .num(a$auc, 3L)
  if (.roc_has_ci(x)) d[[paste0(lv, " CI")]] <- .ci_text(a$lower, a$upper, 3L)
  if (!is.null(a$band_lower)) d[["simultaneous band"]] <- .ci_text(a$band_lower, a$band_upper, 3L)
  out <- c(out, "Area under the ROC curve: HIGHER is better (1 = perfect separation, 0.5 = none)", .table_lines(d), "")
  if (!is.null(x@compare)) {
    m <- x@compare
    d <- data.frame(comparison = paste(m$source1, "-", m$source2), stringsAsFactors = FALSE)
    if (!bin) d$time <- format(m$time)
    d$difference <- .num(m$diff, 3L)
    if (.roc_has_ci(x) && (is.null(x@smooth) || any(is.finite(m$se)))) {
      d[[paste0(lv, " CI")]] <- .ci_text(m$lower, m$upper, 3L)
      d$p <- .pval(m$p)
    }
    if (!is.null(m$band_lower)) d[["simultaneous band"]] <- .ci_text(m$band_lower, m$band_upper, 3L)
    if (!is.null(m$venkatraman)) d[["p (Venkatraman, equal curves)"]] <- .pval(m$venkatraman_p)
    out <- c(out, "Paired differences of the AUC (same subjects)", .table_lines(d), "")
  }
  if (!is.null(x@smooth)) {
    k <- x@smooth$table
    d <- data.frame(source = k$source, stringsAsFactors = FALSE)
    if (x@smooth$method == "binormal") { d$a <- .num(k$a, 3L); d[["SE(a)"]] <- .num(k$a_se, 3L); d$b <- .num(k$b, 3L); d[["SE(b)"]] <- .num(k$b_se, 3L) }
    else { g <- function(v) formatC(v, format = "g", digits = 4L); d[["bandwidth, controls"]] <- g(k$bandwidth_controls); d[["bandwidth, cases"]] <- g(k$bandwidth_cases) }
    d[["empirical AUC"]] <- .num(k$empirical_auc, 3L)
    out <- c(out, if (x@smooth$method == "binormal") "Binormal curve: TPF = Phi(a + b Phi^-1(FPF))" else "Kernel-smoothed curve", .table_lines(d), "")
  }
  if (!is.null(x@partial)) {
    d <- data.frame(source = a$source, stringsAsFactors = FALSE)
    if (!bin) d$time <- format(a$time)
    d$pAUC <- .num(a$pauc, 4L); d$standardised <- .num(a$pauc_std, 3L)
    if (!is.null(a$pauc_lower)) {
      d[[paste0(lv, " CI of pAUC")]] <- .ci_text(a$pauc_lower, a$pauc_upper, 4L)
      d[[paste0(lv, " CI of standardised")]] <- .ci_text(a$pauc_std_lower, a$pauc_std_upper, 3L)
    }
    out <- c(out, paste0("Partial area for ", x@partial$focus, " between ", format(x@partial$lo), " and ", format(x@partial$hi),
                         " (standardised: 1 = perfect, 0.5 = none; McClish 1989)"), .table_lines(d), "")
    if (!is.null(x@compare)) {
      m <- x@compare
      d <- data.frame(comparison = paste(m$source1, "-", m$source2), stringsAsFactors = FALSE)
      if (!bin) d$time <- format(m$time)
      d$difference <- .num(m$pauc_diff, 4L)
      if (!is.null(m$pauc_lower)) { d[[paste0(lv, " CI")]] <- .ci_text(m$pauc_lower, m$pauc_upper, 4L); d$p <- .pval(m$pauc_p) }
      out <- c(out, "Paired differences of the partial area (same subjects)", .table_lines(d), "")
    }
  }
  if (!is.null(x@validation)) {
    v <- x@validation
    d <- data.frame(source = v$source, time = format(v$time), apparent = .num(v$auc, 3L), validated = .num(v$auc_validated, 3L), stringsAsFactors = FALSE)
    out <- c(out, "Validated AUC (the model refitted)", .table_lines(d), "")
  }
  if (!is.null(x@concordance)) {
    k <- x@concordance
    out <- c(out, paste0("Concordance index up to time ", format(k$tau[1L], digits = 4L), " (AUC(t) weighted over the event times; HIGHER is better)"),
             .table_lines(data.frame(source = k$source, C = .num(k$concordance, 3L), stringsAsFactors = FALSE)), "")
  }
  if (!is.null(x@coefficients)) {
    s <- x@censoring
    k <- x@coefficients
    out <- c(out, paste0("Event time in the sensitivity: ", s$link, " model, controls event free at ", format(s$tau, digits = 4L), ", rho ", format(s$rho)),
             .table_lines(data.frame(source = k$source, term = k$term, estimate = .num(k$estimate, 3L), stringsAsFactors = FALSE)), "")
  }
  if (!is.null(x@cutoffs)) {
    k <- x@cutoffs
    d <- data.frame(source = k$source, stringsAsFactors = FALSE)
    if (!bin) d$time <- format(k$time)
    d$criterion <- k$criterion
    # a binormal curve has no thresholds on the scale of the predictor
    scaled <- !identical(x@estimator, "binormal")
    if (scaled) d$threshold <- ifelse(is.na(k$threshold), "-", formatC(k$threshold, format = "g", digits = 4L))
    d$sens <- .num(k$sensitivity, 3L); d$spec <- .num(k$specificity, 3L)
    if (!.roc_incidentlike(x)) { d$PPV <- .num(k$ppv, 3L); d$NPV <- .num(k$npv, 3L) }
    if (!is.null(k$p_adjusted)) d[["adjusted p"]] <- ifelse(k$criterion == "min_p", .pval(k$p_adjusted), "")
    out <- c(out, if (scaled) "Cut-offs (positive: predictor >= threshold), chosen and evaluated on the same data (optimistic)" else "Chosen points of the curve, chosen and evaluated on the same data (optimistic)", .table_lines(d), "")
    if (!is.null(k$sensitivity_lower)) {
      g <- function(v) ifelse(is.na(v), "-", formatC(v, format = "g", digits = 4L))
      d <- d[, intersect(c("source", "time", "criterion"), names(d)), drop = FALSE]
      if (scaled && !is.null(k$threshold_lower)) d$threshold <- ifelse(is.na(k$threshold_lower), format(signif(k$threshold, 4L), trim = TRUE), paste0("(", trimws(g(k$threshold_lower)), ", ", trimws(g(k$threshold_upper)), ")"))
      else if (scaled) d$threshold <- g(k$threshold)
      d$sens <- .ci_text(k$sensitivity_lower, k$sensitivity_upper, 3L); d$spec <- .ci_text(k$specificity_lower, k$specificity_upper, 3L)
      how <- if (is.null(k$threshold_lower)) " confidence rectangles at the thresholds (Zou et al. 1997)"
             else if (any(k$criterion == "threshold")) " intervals: bootstrap for the chosen cut-offs, rectangles of Zou et al. (1997) for the given thresholds"
             else " bootstrap intervals of the cut-offs"
      out <- c(out, paste0(lv, how), .table_lines(d), "")
    }
  }
  if (length(x@notes)) out <- c(out, "Notes:", paste0("  - ", x@notes), "")
  out
}

S7::method(print, SurvXROC) <- function(x, ...) { cat(.roc_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXROC) <- function(object, ...) object
S7::method(as.data.frame, SurvXROC) <- function(x, row.names = NULL, optional = FALSE, what = c("auc", "curves", "compare", "cutoffs", "band", "validation", "auct", "concordance", "coefficients", "baseline", "smooth", "empirical"), ...) {
  what <- match.arg(what)
  out <- switch(what, auc = x@auc, curves = x@curves, compare = x@compare, cutoffs = x@cutoffs, band = x@band, validation = x@validation, auct = x@auct, concordance = x@concordance,
                coefficients = x@coefficients, baseline = x@baseline, smooth = x@smooth$table, empirical = x@empirical)
  if (is.null(out)) stop(switch(what, compare = "there is one predictor: nothing is compared", cutoffs = "no cut-off was computed (cutoff = NULL)",
                                validation = "no validation was computed: call roc_curve(fit = , validation = )",
                                band = "no band was computed: call roc_curve(band = \"pointwise\")",
                                auct = "AUC(t) over the event times is computed with definition = \"incident\" or \"static\" only",
                                smooth = , empirical = "the curve is not smoothed: call roc_curve(outcome = , smooth = \"binormal\" or \"kernel\")",
                                coefficients = , baseline = "a regression model of the ROC curve is fitted with definition = \"static\" only",
                                "the concordance index is computed with definition = \"incident\" and one event type only"), call. = FALSE)
  out
}
.roc_confint <- function(object, parm, level, ...) {
  if (!missing(level) && !identical(level, object@level)) stop("the intervals were computed at level ", object@level, "; call roc_curve(level = ", level, ")", call. = FALSE)
  a <- object@auc
  m <- cbind(a$lower, a$upper)
  dimnames(m) <- list(if (object@kind == "binary") a$source else paste0(a$source, " (time ", format(a$time, trim = TRUE), ")"), c("lower", "upper"))
  if (missing(parm)) m else .sx_parm_rows(m, parm, "row")
}

.roc_col <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")

# what is drawn: the curves of the sources at one time (or of one source at several times), or the AUC over time
# style: legend, reference line, colours, line types and width of the plots
# show: the optional layers of the plots (band, intervals, empirical, partial), each TRUE or FALSE
.roc_show <- function(band, intervals, empirical, partial) {
  show <- list(band = band, intervals = intervals, empirical = empirical, partial = partial)
  bad <- !vapply(show, function(v) isTRUE(v) || isFALSE(v), logical(1))
  if (any(bad)) stop(paste(names(show)[bad], collapse = ", "), " must be TRUE or FALSE", call. = FALSE)
  show
}

.roc_style <- function(legend, reference, col, lty, lwd) {
  if (!(isTRUE(legend) || isFALSE(legend)) || !(isTRUE(reference) || isFALSE(reference))) stop("legend and reference must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(lwd) || length(lwd) != 1L || !is.finite(lwd) || lwd <= 0) stop("lwd must be a positive number", call. = FALSE)
  list(legend = legend, reference = reference, col = col, lty = lty, lwd = lwd)
}

.roc_plot_data <- function(x, what, time, show) {
  if (!show$band) x@band <- NULL
  if (!show$empirical) x@empirical <- NULL
  if (!show$partial) x@partial <- NULL
  if (what == "auc") {
    if (x@kind == "binary") stop("what = \"auc\" draws the AUC over time; a binary outcome has no time (as.data.frame(x) gives the values)", call. = FALSE)
    inc <- .roc_incidentlike(x)
    d <- if (inc) x@auct else x@auc
    if (inc) { d$lower <- NA_real_; d$upper <- NA_real_; d$se <- NA_real_ }
    d$group <- factor(d$source, levels = x@labels)
    bars <- x@auc[show$intervals & is.finite(x@auc$lower), , drop = FALSE]
    bars$group <- factor(bars$source, levels = x@labels)
    sim <- if (show$band && !is.null(d$band_lower)) d[is.finite(d$band_lower), , drop = FALSE]
    return(list(data = d, bars = bars, sim = sim, title = "Time-dependent AUC", sub = paste0(.roc_design_name(x), "; ", .roc_estimator_name(x@estimator)), xlab = "time", ylab = "AUC",
                caption = paste0("Higher is better; the dotted line at 0.5 is no separation.", if (nrow(bars)) paste0(" Vertical bars: ", .pct(x@level), " confidence intervals.") else "",
                                  if (!is.null(sim)) paste0(" Thin dotted lines: simultaneous ", .pct(x@level), " band.") else "")))
  }
  d <- x@curves
  if (x@kind == "survival") {
    if (is.null(time) && length(x@times) > 1L && length(x@labels) > 1L) time <- x@times[length(x@times)]
    if (!is.null(time)) {
      if (length(time) != 1L || is.na(match(time, x@times))) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
      d <- d[d$time == time, , drop = FALSE]
    }
  } else if (.roc_incidentlike(x)) {
    if (is.null(time) && length(x@times) > 1L && length(x@labels) > 1L) time <- x@times[length(x@times)]
    if (!is.null(time)) {
      if (length(time) != 1L || is.na(match(time, x@times))) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
      d <- d[d$time == time, , drop = FALSE]
    }
  } else if (!is.null(time)) stop("a binary outcome has no time", call. = FALSE)
  by_time <- x@kind != "binary" && is.null(time) && length(x@times) > 1L
  key <- if (by_time) d$time else d$source
  val <- unique(key)
  a <- if (by_time) x@auc$auc[match(val, x@auc$time)]
       else if (x@kind == "binary") x@auc$auc[match(val, x@auc$source)]
       else x@auc$auc[match(paste(val, d$time[1L]), paste(x@auc$source, x@auc$time))]
  lab <- paste0(if (by_time) paste0("time ", format(val, trim = TRUE)) else val, " (AUC ", .num(a, 3L), ")")
  d$group <- factor(lab[match(key, val)], levels = lab)
  d$fpr <- .sx_ew("complement", d$specificity)
  bd <- x@band
  if (!is.null(bd)) {
    if (!is.null(time)) bd <- bd[bd$time == time, , drop = FALSE]
    bkey <- if (by_time) bd$time else bd$source
    bd$group <- factor(lab[match(bkey, val)], levels = lab)
    bd <- bd[is.finite(bd$lower) & is.finite(bd$upper), , drop = FALSE]
  }
  # the range of the partial area: a strip of false positive rates (specificity) or of sensitivities
  part <- if (!is.null(x@partial)) {
    q <- x@partial
    if (q$focus == "specificity") list(xmin = .sx_ew("complement", q$hi), xmax = .sx_ew("complement", q$lo), ymin = 0, ymax = 1)
    else list(xmin = 0, xmax = 1, ymin = q$lo, ymax = q$hi)
  }
  emp <- x@empirical
  if (!is.null(emp)) {
    emp$group <- factor(lab[match(emp$source, val)], levels = lab)
    emp$fpr <- .sx_ew("complement", emp$specificity)
  }
  # confidence rectangles of the kernel curve at the thresholds
  rect <- x@cutoffs
  if (show$intervals && !is.null(rect) && identical(x@estimator, "kernel") && !is.null(rect$sensitivity_lower)) {
    rect <- rect[if (x@interval == "if") TRUE else rect$criterion == "threshold", , drop = FALSE]
    rect <- rect[is.finite(rect$sensitivity_lower) & is.finite(rect$specificity_lower), , drop = FALSE]
  } else rect <- NULL
  if (!is.null(rect) && nrow(rect)) {
    rect$group <- factor(lab[match(rect$source, val)], levels = lab)
    rect$fpr <- .sx_ew("complement", rect$specificity)
    rect$left <- .sx_ew("complement", rect$specificity_upper); rect$right <- .sx_ew("complement", rect$specificity_lower)
  } else rect <- NULL
  list(data = d, band = bd, part = part, emp = emp, rect = rect, title = if (x@kind == "binary") "ROC curve" else if (by_time) paste0("ROC curves of ", x@labels[1L]) else paste0("ROC curve at time ", format(d$time[1L])),
       sub = if (x@kind == "binary") paste0(.roc_estimator_name(x@estimator), if (is.null(x@smooth)) " estimate") else paste0(.roc_design_name(x), "; ", .roc_estimator_name(x@estimator)),
       xlab = "1 - specificity", ylab = "sensitivity",
       caption = paste0("The closer a curve is to the top-left corner the better; the dotted diagonal is no separation.",
                        if (!is.null(emp)) " Thin step lines: empirical curve.",
                        if (!is.null(bd)) paste0(" Shaded: pointwise ", .pct(x@level), if (x@B > 0L) " bootstrap band." else " band (Zou et al. 1997)."),
                        if (!is.null(rect)) paste0(" Boxes: confidence rectangles at the thresholds (", .pct(x@level), " per side)."),
                        if (!is.null(part)) paste0(" Grey strip: range of the partial area (", x@partial$focus, " ", format(x@partial$lo), " to ", format(x@partial$hi), ").")))
}

S7::method(plot, SurvXROC) <- function(x, what = c("curve", "auc"), time = NULL, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                    band = TRUE, intervals = TRUE, empirical = TRUE, partial = TRUE, caption = .sx_auto, legend = TRUE,
                                    reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  .sx_check_args()
  what <- match.arg(what)
  p <- .roc_plot_data(x, what, time, .roc_show(band, intervals, empirical, partial))
  st <- .roc_style(legend, reference, col, lty, lwd)
  if (!inherits(caption, "sx_auto")) p$caption <- caption
  lb <- .sx_override(p[c("title", "sub", "xlab", "ylab")], title, subtitle, xlab, ylab)
  d <- p$data
  g <- levels(droplevels(d$group)); K <- length(g)
  col <- rep_len(if (is.null(st$col)) .roc_col[(seq_len(K) - 1L) %% 6L + 1L] else st$col, K)
  lty <- rep_len(if (is.null(st$lty)) (seq_len(K) - 1L) %% 6L + 1L else st$lty, K)
  lwd <- st$lwd
  ln <- if (is.null(p$caption)) character(0) else strwrap(p$caption, 90)   # the bottom margin holds every line of the caption
  leg_plan <- if (st$legend) .sx_legend_plan(g, 0.85) else list(lines = 0)         # the legend sits below the panel, never over a curve
  op <- graphics::par(mar = c(max(6, 4.2 + 0.9 * length(ln)) + leg_plan$lines, 4.2, 3.2, 1)); on.exit(graphics::par(op))
  str_or <- function(v) if (is.null(v)) "" else v
  if (what == "curve") {
    .sx_canvas(list(...), NA, xlim = c(0, 1), ylim = c(0, 1), xlab = str_or(lb$xlab), ylab = str_or(lb$ylab), asp = 1)
    if (!is.null(p$part)) graphics::rect(p$part$xmin, p$part$ymin, p$part$xmax, p$part$ymax, col = grDevices::adjustcolor("grey50", alpha.f = 0.15), border = NA)
    if (st$reference) graphics::abline(0, 1, lty = 3, col = "grey50")
    for (k in seq_len(K)) {
      r <- p$band[p$band$group == g[k], , drop = FALSE]
      if (!is.null(p$band) && nrow(r)) graphics::polygon(c(r$fpr, rev(r$fpr)), c(r$lower, rev(r$upper)), col = grDevices::adjustcolor(col[k], alpha.f = 0.18), border = NA)
    }
    if (!is.null(p$emp)) for (k in seq_len(K)) {
      r <- p$emp[p$emp$group == g[k], , drop = FALSE]
      graphics::lines(r$fpr, r$sensitivity, col = grDevices::adjustcolor(col[k], alpha.f = 0.55), lwd = 1)
    }
    for (k in seq_len(K)) { r <- d[d$group == g[k], , drop = FALSE]; graphics::lines(r$fpr, r$sensitivity, col = col[k], lty = lty[k], lwd = lwd) }
    if (!is.null(p$rect)) {
      j <- match(p$rect$group, g)
      graphics::rect(p$rect$left, p$rect$sensitivity_lower, p$rect$right, p$rect$sensitivity_upper, border = col[j], lty = lty[j])
      graphics::points(p$rect$fpr, p$rect$sensitivity, col = col[j], pch = 19, cex = 0.7)
    }
    if (st$legend) .sx_legend_below(g, col = col, lty = lty, lwd = lwd, cex = 0.85)
  } else {
    y <- range(c(0.5, d$auc, p$bars$lower, p$bars$upper, p$sim$band_lower, p$sim$band_upper), na.rm = TRUE)
    .sx_canvas(list(...), NA, xlim = range(d$time), ylim = y, xlab = str_or(lb$xlab), ylab = str_or(lb$ylab))
    if (st$reference) graphics::abline(h = 0.5, lty = 3, col = "grey50")
    for (k in seq_len(K)) {
      r <- d[d$group == g[k], , drop = FALSE]
      v <- p$bars[p$bars$group == g[k], , drop = FALSE]
      graphics::segments(v$time, v$lower, v$time, v$upper, col = col[k])
      if (!is.null(p$sim)) {
        w <- p$sim[p$sim$group == g[k], , drop = FALSE]
        graphics::lines(w$time, w$band_lower, col = col[k], lty = 3); graphics::lines(w$time, w$band_upper, col = col[k], lty = 3)
      }
      graphics::lines(r$time, r$auc, col = col[k], lty = lty[k], lwd = lwd, type = if (.roc_incidentlike(x)) "l" else "o", pch = 14L + k)
    }
    if (st$legend) .sx_legend_below(g, col = col, lty = lty, pch = if (.roc_incidentlike(x)) NULL else 14L + seq_len(K), lwd = lwd, cex = 0.85)
  }
  .sx_title(lb$title, line = 1.6)
  .sx_mtext(lb$sub, side = 3, line = 0.4, cex = 0.8, col = "grey30")
  for (i in seq_along(ln)) graphics::mtext(ln[i], side = 1, line = 3.9 + 0.9 * (i - 1L), cex = 0.7, col = "grey30", adj = 0)
  invisible(x)
}

.roc_autoplot <- function(object, what = c("curve", "auc"), time = NULL, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                          band = TRUE, intervals = TRUE, empirical = TRUE, partial = TRUE, caption = .sx_auto, legend = TRUE,
                          reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what)
  p <- .roc_plot_data(object, what, time, .roc_show(band, intervals, empirical, partial))
  st <- .roc_style(legend, reference, col, lty, lwd)
  if (!inherits(caption, "sx_auto")) p$caption <- caption
  width <- .sx_ew("mul", st$lwd, 0.45)   # 2 in base graphics is 0.9 in ggplot2
  lb <- .sx_override(p[c("title", "sub", "xlab", "ylab")], title, subtitle, xlab, ylab)
  gg <- function(nm) getExportedValue("ggplot2", nm)
  aes <- gg("aes")
  d <- p$data
  d$group <- droplevels(d$group)
  g <- levels(d$group)
  cols <- stats::setNames(rep_len(if (is.null(st$col)) .roc_col[(seq_along(g) - 1L) %% 6L + 1L] else st$col, length(g)), g)
  caption <- if (!is.null(p$caption)) paste(strwrap(p$caption, 72), collapse = "\n")
  if (!is.null(lb$sub)) lb$sub <- paste(strwrap(lb$sub, 60), collapse = "\n")
  out <- if (what == "curve") {
    gg("ggplot")(d, aes(x = .data$fpr, y = .data$sensitivity, colour = .data$group, linetype = .data$group)) +
      (if (!is.null(p$part)) gg("annotate")("rect", xmin = p$part$xmin, xmax = p$part$xmax, ymin = p$part$ymin, ymax = p$part$ymax, fill = "grey50", alpha = 0.15)) +
      (if (!is.null(p$band)) gg("geom_ribbon")(data = p$band, mapping = aes(x = .data$fpr, ymin = .data$lower, ymax = .data$upper, fill = .data$group), inherit.aes = FALSE, alpha = 0.18)) +
      (if (!is.null(p$band)) gg("scale_fill_manual")(values = cols, guide = "none")) +
      (if (st$reference) gg("geom_abline")(slope = 1, intercept = 0, linetype = 3, colour = "grey50")) +
      (if (!is.null(p$emp)) gg("geom_path")(data = p$emp, mapping = aes(x = .data$fpr, y = .data$sensitivity, colour = .data$group, group = .data$group), inherit.aes = FALSE, linewidth = 0.3, alpha = 0.55)) +
      gg("geom_path")(linewidth = width) +
      (if (!is.null(p$rect)) gg("geom_rect")(data = p$rect, mapping = aes(xmin = .data$left, xmax = .data$right, ymin = .data$sensitivity_lower, ymax = .data$sensitivity_upper, colour = .data$group, linetype = .data$group), inherit.aes = FALSE, fill = NA, linewidth = 0.4)) +
      (if (!is.null(p$rect)) gg("geom_point")(data = p$rect, mapping = aes(x = .data$fpr, y = .data$sensitivity, colour = .data$group), inherit.aes = FALSE, size = 1.8)) +
      gg("coord_equal")(xlim = c(0, 1), ylim = c(0, 1))
  } else {
    gg("ggplot")(d, aes(x = .data$time, y = .data$auc, colour = .data$group, linetype = .data$group, shape = .data$group)) +
      (if (st$reference) gg("geom_hline")(yintercept = 0.5, linetype = 3, colour = "grey50")) + gg("geom_line")(linewidth = width) + (if (!.roc_incidentlike(object)) gg("geom_point")(size = 2)) +
      (if (nrow(p$bars)) gg("geom_linerange")(data = p$bars, mapping = aes(x = .data$time, ymin = .data$lower, ymax = .data$upper, colour = .data$group), inherit.aes = FALSE)) +
      (if (!is.null(p$sim)) gg("geom_line")(data = p$sim, mapping = aes(x = .data$time, y = .data$band_lower, colour = .data$group, group = .data$group), inherit.aes = FALSE, linetype = 3)) +
      (if (!is.null(p$sim)) gg("geom_line")(data = p$sim, mapping = aes(x = .data$time, y = .data$band_upper, colour = .data$group, group = .data$group), inherit.aes = FALSE, linetype = 3))
  }
  out + gg("scale_colour_manual")(values = cols, name = NULL) + (if (is.null(st$lty)) gg("scale_linetype_discrete")(name = NULL)
     else gg("scale_linetype_manual")(values = stats::setNames(rep_len(st$lty, length(g)), g), name = NULL)) +
    (if (what == "auc" && !.roc_incidentlike(object)) gg("scale_shape_discrete")(name = NULL)) +
    gg("labs")(title = lb$title, subtitle = lb$sub, x = lb$xlab, y = lb$ylab, caption = caption) + gg("theme_minimal")(base_size = 12) +
    gg("theme")(legend.position = if (st$legend) "bottom" else "none", legend.direction = "vertical")
}

S7::method(.autoplot_generic, SurvXROC) <- function(object, ...) .roc_autoplot(object, ...)

S7::method(simulate, SurvXROC) <- .sx_no_simulate("an ROC analysis", "it describes how predictors separate cases from controls and specifies no model of the outcome; simulate from the fitted model instead")
