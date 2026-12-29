\name{roc_curve}
\alias{roc_curve}
\alias{SurvXROC}
\title{ROC curves of risk predictions and markers, for survival, competing risks and binary outcomes}
\usage{
roc_curve(
  x,
  time = NULL,
  status = NULL,
  data = NULL,
  outcome = NULL,
  times = NULL,
  cause = NULL,
  definition = c("cumulative", "incident", "static"),
  estimator = NULL,
  span = NULL,
  controls = c("all", "event_free"),
  censoring = NULL,
  check_censoring = TRUE,
  se = c("estimated", "conservative"),
  level = 0.95,
  weights = NULL,
  cluster = NULL,
  predict = NULL,
  cutoff = "youden",
  target = NULL,
  entry = NULL,
  tau = NULL,
  link = c("probit", "logit"),
  basis = c("log", "linear"),
  degree = 1L,
  rho = 1,
  trim = 0.02,
  cost = 1,
  interval = c("if", "bootstrap", "none"),
  band = c("none", "pointwise", "simultaneous"),
  B = 1000L,
  seed = NULL,
  rng = c("R", "core"),
  landmark = NULL,
  fit = NULL,
  validation = c("none", "cv", "bootstrap"),
  folds = 10L,
  partial = NULL,
  focus = c("specificity", "sensitivity"),
  smooth = c("none", "binormal", "kernel"),
  adjust = 1,
  thresholds = NULL,
  test = c("none", "venkatraman"),
  eps = 0.05
)
}
\arguments{
\item{x}{a fitted model, a \code{\link{risk_input}} object, a numeric marker (larger = higher risk), names of columns
of \code{data}, or a named list of these (the predictors are then compared, paired on the same subjects).}

\item{time, status}{follow-up time and event indicator (0 = censored, 1, 2, ... = the causes), as vectors or column
names of \code{data}; taken from a fitted model when omitted.}

\item{data}{data frame with the outcome, the markers and the covariates of the models.}

\item{outcome}{binary outcome instead of \code{time} and \code{status}: 0/1, logical or a factor with two levels
(the second level is the case), as a vector or a column name of \code{data}.}

\item{times}{times \eqn{t} at which the curves are computed; the default is the quartiles of the times of the events
of interest, or the times of the \code{risk_input} objects.}

\item{cause}{event type of interest (default 1).}

\item{definition}{\code{"cumulative"} (cases: event by \eqn{t}; the default), \code{"incident"} (cases: event at
\eqn{t}; controls: event-free beyond \eqn{t}) or \code{"static"} (cases: event at \eqn{t}; controls: event-free
beyond \code{tau}, one event type only).}

\item{estimator}{for \code{definition = "cumulative"}: \code{"ipcw"} (default; inverse probability of censoring
weighting, Blanche et al. 2013), \code{"km"} (Kaplan-Meier and Bayes' theorem) or \code{"nne"} (nearest neighbour),
both of Heagerty et al. (2000); \code{"recursive"} (Chambless and Diao 2006, a Kaplan-Meier type recursion),
\code{"cox"} (the same authors: from the survival probabilities of a Cox model of the predictor) and
\code{"weighted"} (Li, Greene and Hu 2018: a subject censored before \eqn{t} counts as a case with its estimated
probability of the event, from a neighbourhood of the predictor). All but \code{"ipcw"} are for one event type only.
For \code{definition = "incident"}: the estimate of the
coefficient \eqn{\gamma(t)} of the hazard model of the marker, \code{"cox"} (default; constant coefficient),
\code{"schoenfeld"} (local linear smoothing of the scaled Schoenfeld residuals) or \code{"local"} (local linear
partial likelihood); the last two allow the effect of the marker to change over time (Heagerty and Zheng 2005).
For \code{definition = "static"} there is one estimator, \code{"regression"}.}

\item{span}{for \code{estimator = "nne"}: half-width of the neighbourhood as a proportion of the subjects; for
\code{"weighted"}: proportion of the subjects in the neighbourhood of a value of the predictor; for
\code{"schoenfeld"} and \code{"local"}: proportion of the event times in the smoothing window; between 0 and 1. It has
no default: Heagerty et al. (2000) note that values of order \eqn{n^{-1/3}} are consistent for \code{"nne"}, and
Heagerty and Zheng (2005) used a window of order \eqn{n^{-1/5}} for the smoothed coefficients.}

\item{controls}{with competing risks and \code{estimator = "ipcw"}: \code{"all"} (every subject who is not a case,
competing events included) or \code{"event_free"} (subjects without any event by \eqn{t}).}

\item{censoring, check_censoring}{censoring model of the weights, as in \code{\link{assess}} (only
\code{estimator = "ipcw"}).}

\item{se}{\code{"estimated"}: the standard errors include the estimation of the censoring distribution;
\code{"conservative"}: the weights are taken as known.}

\item{level}{confidence level.}

\item{weights}{case weights (vector or column name of \code{data}).}

\item{cluster}{cluster identifier (vector or column name of \code{data}) for cluster-robust standard errors.}

\item{predict}{prediction function for models of other packages, as in \code{\link{assess}}.}

\item{cutoff}{criteria for the choice of a threshold, any of \code{"youden"} (largest sensitivity + specificity - 1;
Youden 1950), \code{"accuracy"} (largest proportion of correct classifications at the observed prevalence),
\code{"sens"} (largest specificity with sensitivity at least \code{target}) and \code{"spec"} (largest sensitivity
with specificity at least \code{target}), \code{"topleft"} (point closest to sensitivity 1 and specificity 1; Perkins
and Schisterman 2006) and \code{"cost"} (smallest cost of the wrong classifications at the observed prevalence
\eqn{p}, \eqn{r p (1 - sens) + (1 - p)(1 - spec)}, Lopez-Raton et al. 2014). Further criteria on the points of the
curve (Lopez-Raton et al. 2014): \code{"sens_spec"} (sensitivity closest to specificity), \code{"max_min"} (largest
of the smaller of the two), \code{"product"} (largest product), \code{"odds_ratio"} (largest diagnostic odds ratio,
points with sensitivity or specificity 0 or 1 left out), \code{"kappa"} (largest agreement beyond chance),
\code{"minimax"} (smallest of the larger of the two error rates weighted by the prevalence), \code{"ppv"} and
\code{"npv"} (largest sensitivity, specificity, with a predictive value of at least \code{target}),
\code{"ppv_npv"} (predictive values closest to each other), \code{"proc01"} (predictive values closest to 1) and
\code{"min_p"} (largest chi-square of the two-by-two table, with the corrected p-value of Altman et al. 1994;
binary outcome). Model-based Youden cut-offs for a binary outcome: \code{"youden_normal"},
\code{"youden_boxcox"} and \code{"youden_kernel"} (Fluss et al. 2005) and \code{"youden_bagged"} (mean of the
thresholds of the bootstrap samples, Thiele and Hirschfeld 2021; with \code{interval = "bootstrap"}).}

\item{target}{target value for the criteria \code{"sens"}, \code{"spec"}, \code{"ppv"} and \code{"npv"}.}

\item{entry}{for \code{definition = "incident"}: entry times of subjects with delayed entry (vector or column name of
\code{data}); taken from a fitted model with delayed entry when omitted.}

\item{tau}{for \code{definition = "incident"}: upper limit of the concordance index; default the last event time of the
cause. For \code{definition = "static"} (required, no default): the controls are the subjects event-free at
\code{tau}, and \code{times} may not exceed it.}

\item{link}{for \code{definition = "static"}: \code{"probit"} (default; the binormal model) or \code{"logit"} of the
sensitivity.}

\item{basis, degree}{for \code{definition = "static"}: the sensitivity depends on the event time through a polynomial
of degree 1 (default), 2 or 3 in \code{log(time)} (\code{basis = "log"}, default) or \code{time}
(\code{"linear"}).}

\item{rho}{for \code{definition = "static"}: weight of the subjects censored before \code{tau} (default 1); 0 leaves
them out (Cai et al. 2003).}

\item{trim}{for \code{definition = "static"}: the coefficients of the event time are estimated from the thresholds
between the sample quantiles \code{trim} and \code{1 - trim} of the marker (default 0.02).}

\item{cost}{for \code{cutoff = "cost"}: cost \eqn{r} of a false negative relative to that of a false positive (default
1, the same as \code{"accuracy"}).}

\item{interval}{confidence intervals of the AUC and of the paired differences: \code{"if"} (influence functions; the
default where they exist, that is binary outcomes and \code{estimator = "ipcw"}), \code{"bootstrap"} (percentile
intervals, standard deviation of the samples as standard error, intervals of the cut-offs as well) or
\code{"none"} (the default elsewhere).}

\item{band}{\code{"none"} (default), \code{"pointwise"} (percentile bootstrap band of the curve at fixed false
positive rates) or \code{"simultaneous"} (band of AUC\eqn{(t)} and of its paired differences over all the
\code{times} together, Blanche et al. 2013; \code{estimator = "ipcw"} with at least two times).}

\item{B}{number of bootstrap samples or multiplier draws (at least 100; default 1000), and of bootstrap replicates of
\code{validation = "bootstrap"} (default 200).}

\item{seed, rng}{seed and generator of the resampling: \code{rng = "R"} (default) uses R's generator, \code{"core"} the
generator of the C++ core, which needs a whole number as \code{seed}.}

\item{landmark}{one time \eqn{s}: evaluate the subjects still at risk at \eqn{s}, with \code{times} counted from it,
as in \code{\link{assess}} (\code{definition = "cumulative"}). \code{time} and \code{status} are needed for markers, predicted risks and
landmark supermodels. A model fitted with delayed entry is evaluated in this way only.}

\item{fit, validation, folds}{validation of the AUC by refitting, as in \code{\link{assess}}: \code{fit} is
\code{function(data)} (or a named list of such functions) returning the fitted model (default: a model of this package is
refitted from its stored call), \code{validation} is
\code{"cv"} (\code{folds}-fold cross-validation, default 10) or \code{"bootstrap"} (optimism correction).}

\item{partial}{two numbers between 0 and 1, the range of the specificity (or of the sensitivity, see \code{focus})
over which the partial area under each curve is computed, for example \code{c(0.9, 1)} (McClish 1989; for
time-dependent curves an extension, see Details); \code{NULL} (default): none.}

\item{focus}{quantity to which \code{partial} refers: \code{"specificity"} (default) or \code{"sensitivity"}.}

\item{smooth}{for a binary outcome: \code{"none"} (default; the empirical step curve), \code{"binormal"} (the curve
\eqn{TPF = \Phi(a + b \Phi^{-1}(FPF))} fitted by maximum likelihood to the ordered values, Metz, Herman and Shen
1998) or \code{"kernel"} (the distributions of the predictor among cases and among controls are each smoothed with a
biweight kernel, Zou, Hall and Shapiro 1997). The AUC, partial area, cut-offs and plot are then those of the smoothed
curve.}

\item{adjust}{for \code{smooth = "kernel"}: multiplier of both bandwidths (default 1: the bandwidth
\eqn{0.9 \min(SD, IQR/1.34) n^{-1/5}} of each group).}

\item{thresholds}{for \code{smooth = "kernel"}: values of the predictor at which the sensitivity and specificity of the
smoothed curve are reported with their confidence rectangle (rows \code{"threshold"} of \code{cutoffs}); the same
values are used for every predictor.}

\item{test}{\code{"none"} (default) or \code{"venkatraman"}: permutation test that two predictors of a binary outcome
have the same ROC curve (Venkatraman and Begg 1996), with \code{B} permutations; it can reject when the areas are
equal and the curves cross.}

\item{eps}{for \code{cutoff = "min_p"}: the fraction of positives is kept between \code{eps} and \code{1 - eps}
(default 0.05).}
}
\value{
An S7 object of class \code{SurvXROC} with slots \code{curves} (one row per point: source, time, threshold,
  sensitivity, specificity, ppv, npv), \code{auc} (source, time, auc, se, lower, upper), \code{compare} (paired
  differences of the AUCs), \code{cutoffs}, \code{auct} (incident and static definitions: AUC at every event time,
  with the coefficient of the hazard model for the former) and \code{concordance} (incident definition only),
  \code{coefficients} and \code{baseline} (static definition only: the coefficients of the basis of the event time, and
  \eqn{h(y)} at every threshold; infinite where the sensitivity is 0 or 1 at every time), \code{band} (pointwise band:
  source, time, fpr, lower, upper), \code{validation} (apparent and validated AUC), \code{notes} and the settings used.
  With \code{partial} \code{auc} has \code{pauc} and \code{pauc_std} (with the bootstrap also \code{pauc_se} and the
  limits of both) and \code{compare} has \code{pauc_diff} (with the bootstrap also \code{pauc_se}, limits and
  \code{pauc_p}).
  With \code{interval = "bootstrap"} \code{cutoffs} has the limits of the threshold, sensitivity and specificity, and with
  \code{band = "simultaneous"} \code{auc} and \code{compare} have \code{band_lower} and \code{band_upper}.
  With \code{smooth} \code{curves} are those of the smoothed curve (with a binormal curve \code{threshold} is \code{NA}),
  \code{smooth} has the parameters (\code{a}, \code{b} and standard errors, or the bandwidths, with the empirical AUC)
  and \code{empirical} the empirical curve.

\strong{Smoothed curves (binary outcome).} The binormal curve assumes that some increasing transformation of the
predictor is normal both among the cases and among the controls; the transformation is not needed, only the order of
the values is used, so the fit does not change under it. The categories of the likelihood are the runs of one outcome
in the ordered values, all of which are kept. Its parameters \eqn{a} and \eqn{b} are printed with standard errors, the
area is \eqn{\Phi(a / \sqrt{1 + b^2})} with a delta-method standard error, and a point of the curve has no threshold
on the scale of the predictor. The kernel curve makes no assumption about the form of the curve, but depends on the
bandwidth and on the scale of the predictor: a predictor with a long tail is better transformed first (for example by
its logarithm): in a simulation with log-normal values taken as they are and a true AUC of 0.9 the kernel AUC was
0.02 to 0.03 too low and its 95\% interval covered the true value in 64 to 76\% of the samples, against 94 to 95\% after
the logarithm. Its AUC is the trapezoidal area of the smoothed curve with the standard error of the empirical area
and an interval on the scale \eqn{-\log(1 - AUC)} (Zou et al. 1997). Intervals of the difference of two smoothed areas,
of partial areas come from \code{interval = "bootstrap"}, in which each sample is smoothed again.

\strong{Intervals of the kernel curve} from the formulas of Zou et al. (1997), used unless
\code{interval = "bootstrap"} or \code{cluster} is given. With \code{band = "pointwise"} the band is the vertical
interval of the sensitivity at a false positive rate, on the logit scale (their eq. 4-6); there is none where the
smoothed sensitivity is 0 or 1, and near the corners of the plot, where one density almost vanishes, it can be very
wide and irregular. At a threshold, chosen by \code{cutoff} or given by \code{thresholds}, sensitivity and specificity
each have an interval on the logit scale, and the two form a confidence rectangle, drawn in the plot; each side holds
at \code{level}, the rectangle as a whole at about its square (0.90 for 0.95), and a threshold chosen from the same
data is treated as fixed. The partial area has a standard error from their eq. 8 and an interval on the scale
\eqn{-\log(width - area)} (the square of the width of the subintervals is used where the paper writes \eqn{1/N^2},
which holds for a range of width 1 only). With \code{smooth = "binormal"}, and for cut-offs, areas and the band with
\code{interval = "bootstrap"}, the intervals are those of the bootstrap; \code{thresholds} keep their rectangles. \code{as.data.frame(x, what = "smooth")} gives the parameters or bandwidths and
\code{what = "empirical"} the empirical curve, which the plot shows as a thin line.

\strong{Plot.} \code{plot(x, what = c("curve", "auc"), time = NULL)} and \code{ggplot2::autoplot(x)} draw the curves or
the AUC over time; \code{title}, \code{subtitle}, \code{xlab} and \code{ylab} replace the texts (\code{NULL} removes
one), and so does \code{caption} (the note under the figure). \code{legend = FALSE} removes the legend,
\code{reference = FALSE} the line of no separation, and \code{col}, \code{lty} (one value per curve, recycled) and
\code{lwd} set the colours, line types and width. Everything drawn besides the curves can be left out, without computing again: \code{band = FALSE} (the pointwise
band of the curve, or the simultaneous band of AUC\eqn{(t)}), \code{intervals = FALSE} (the confidence rectangles of a
kernel curve with their points, or the vertical intervals of AUC\eqn{(t)}), \code{empirical = FALSE} (the empirical
curve behind a smoothed one) and \code{partial = FALSE} (the strip of the partial area). All are \code{TRUE} by
default; the caption describes what is drawn.

\strong{Interpreting the result:} an AUC of 1 means that every case has a higher value than every control, 0.5 that
the predictor does not separate them. The value at time \eqn{t} refers to events by \eqn{t}, not to the whole
follow-up. A pointwise interval or band holds for one time or false positive rate, a simultaneous band for all the
times together. With \code{definition = "incident"} it refers to the subjects still at risk at \eqn{t}; at late times the
risk set is small and AUC\eqn{(t)} varies strongly. With \code{definition = "static"} a negative coefficient of the
event time (probit or logit scale) means that the marker of those who fail later is closer to that of the controls,
and AUC\eqn{(t)} is a smooth function implied by the model, not a separate estimate at each time.

A standardised partial area of 0.5 means no better than chance within the range, 1 a perfect curve there; it can be
below 0.5 where the curve is under the diagonal, which is noted. Partial areas over different ranges are not
comparable. With a time-dependent curve it refers, like the AUC, to the cases and controls at that time.

\strong{Assumptions and how to check them:} censoring independent of the event time and the predictors for the
marginal weights (give \code{censoring = ~ x} when it depends on covariates) and for \code{"km"}; \code{"nne"} allows
censoring to depend on the predictor. The incident definition assumes censoring independent of the event time and the
marker and, for \code{"cox"}, a hazard ratio of the marker that is constant in time (check with \code{\link{ph_test}};
otherwise use \code{"schoenfeld"} or \code{"local"}). The static definition assumes censoring independent of the
event time and the marker and the chosen form of the dependence on the event time, the same at every threshold;
compare with a higher \code{degree} or with the other \code{basis}.

\strong{Messages and common problems:} no curve at a time without a case or a control; times beyond the last observed
time give unreliable values and a warning; a curve of \code{estimator = "km"} need not be monotone. Bootstrap samples
in which no estimate exists at a time are left out and counted in a note. The static
definition stops when \code{tau} leaves no case or no control, or when the event times cannot determine the
coefficients. With \code{smooth = "binormal"} there is no estimate when the cases and controls are completely
separated or give fewer than three runs. Weights cannot be used with \code{smooth}; with \code{cluster} the intervals
come from the bootstrap only. A smoothed curve that departs visibly from the empirical one does not fit: for
\code{"binormal"} try \code{"kernel"}, for \code{"kernel"} a smaller \code{adjust} or a transformed predictor.

\strong{Works with:} every model for which \code{\link{assess}} computes predicted risks, \code{\link{risk_input}},
and numeric markers; with \code{definition = "incident"} and \code{"static"} numeric markers and models with a linear
predictor.

\strong{Validation:} compared with \code{timeROC}, \code{survivalROC}, \code{pROC} and, for the incident definition,
\code{risksetROC}; no package computes the static definition, which was compared with the binary regression of
\code{stats::glm} (\code{rho = 0}) and with the true values in a simulation. The binormal fit was compared with a general
optimiser applied to the same likelihood and the kernel curve with \code{stats::density} and numerical integration;
\code{pROC} smooths by a least squares line on the normal deviate scale and by a Gaussian kernel, so its values differ. The analytic intervals of the kernel curve agree with the formulas written out in R; in a
simulation with normal values (50 to 200 per group) the 95\% intervals of the band, of the two sides of the rectangle and
of the partial area covered the true value in 94 to 98\% of the samples.
}
\description{
Time-dependent ROC curves, the area under them (AUC) with confidence intervals and paired comparisons, predictive
values and cut-offs, for one or several predictors: fitted models of this package, \code{\link{risk_input}} objects
or numeric markers (larger values meaning higher risk). For a time \eqn{t} the cases are the subjects with the event
of interest by \eqn{t} and the controls are the other subjects at \eqn{t} (cumulative cases, dynamic controls;
Heagerty, Lumley and Pepe 2000; Blanche, Dartigues and Jacqmin-Gadda 2013). With \code{definition = "incident"} the
cases are the subjects with the event at \eqn{t} and the controls those still event-free beyond \eqn{t} (Heagerty and
Zheng 2005), which describes how well the marker separates, among the subjects at risk, those who fail now from those
who do not; AUC\eqn{(t)} over the event times and its weighted mean, a concordance index, are returned as well. With
\code{definition = "static"} the cases are those with the event at \eqn{t} and the controls, the same for every
\eqn{t}, those event-free at a fixed time \code{tau} (Cai et al. 2003), so that changes of AUC\eqn{(t)} come from the
cases only. With \code{outcome} the classical ROC
curve of a binary outcome is computed (DeLong, DeLong and Clarke-Pearson 1988); \code{\link{assess}(p, outcome = )} adds the
Brier score, calibration and the decision curve of predicted probabilities.
}
\details{
\strong{Use it when} the question is how well a marker or a predicted risk separates subjects with and without the
event by a time (or a binary outcome), at which threshold, and whether one predictor separates better than another;
\code{definition = "incident"} when the question is how that ability changes over follow-up time;
\code{definition = "static"} when the question is how early before the event the marker separates future cases from
subjects who remain event-free for a long time.

\strong{Use something else when} calibration, the Brier score, the concordance index or decision curves are wanted
(\code{\link{assess}}), or the net benefit of a threshold (\code{\link{decision_curve}}).

A subject is classified as positive when the predictor is at least the threshold. The area is computed by the
  trapezoidal rule, so that tied values count one half. Positive and negative predictive values are those of Uno et
  al. (2007) for the weighting estimator (weighted true positives over weighted positives, weighted true negatives over weighted negatives; both lie in [0, 1]) and of Zheng et al. (2008) for the other two. Standard errors of the AUC come
  from the influence functions of Blanche et al. (2013), for a binary outcome from DeLong et al. (1988); differences
  between predictors are tested with the paired form of the same variance. No standard error is computed for
  \code{estimator = "km"} and \code{"nne"}. A cut-off chosen on the data that are used to report its sensitivity and
  specificity gives optimistic values.

  With \code{definition = "incident"} the sensitivity at \eqn{t} is the share of the risk set above the threshold, each
  subject weighted by \eqn{\exp\{M\gamma(t)\}}, and the false positive rate is the share among the subjects of the risk
  set who have no event at \eqn{t} (Heagerty and Zheng 2005). With competing risks \eqn{\gamma(t)} is that of the
  cause-specific hazard and the controls are free of every cause (Saha and Heagerty 2010). The marker must have one
  value per subject: a numeric vector, or the linear predictor of a \code{cox}, \code{fg}, Cox \code{csc}, \code{coxph}
  or \code{cph} fit. The concordance index is \eqn{\sum AUC(t_j) w_j / \sum w_j} over the event times up to \code{tau},
  with \eqn{w_j} proportional to the Kaplan-Meier density times survival at \eqn{t_j}; it is not computed with competing
  events. No standard error and no predictive values are computed, and \code{censoring}, \code{controls}, \code{se},
  \code{cluster} and \code{cutoff = "accuracy"} are refused.

  With \code{definition = "static"} the sensitivity is the regression model \eqn{P(Y \ge y | T = t) =
  g\{\alpha' \eta(t) + h(y)\}} for \eqn{t \le \tau}{t <= tau}, with \eqn{g} the inverse of \code{link},
  \eqn{\eta} the polynomial basis and \eqn{h} unspecified, and the false positive rate \eqn{P(Y \ge y | T > \tau)}
  is unspecified (Cai et al. 2003, models (3) and (4) without covariates). The estimating equations are first solved
  with the subjects whose status at \code{tau} is known; with \code{rho > 0} they are solved again with the censored
  subjects, each contributing the probability that its marker exceeds the threshold given that it was event-free at
  the censoring time, computed with the Kaplan-Meier estimator. The distribution of the marker on the chosen
  quantiles weights the thresholds. With \code{rho > 0} the estimated curve need not be exactly monotone. No standard
  error and no predictive values are computed; delayed entry, competing events, \code{censoring}, \code{controls},
  \code{se}, \code{cluster}, \code{span} and \code{cutoff = "accuracy"} are refused. Covariate effects on the
  sensitivity and repeated measurements of a marker, which the models of Cai et al. also cover, are not available.

  With \code{partial = c(lo, hi)} the area of the empirical curve over the false positive rates \eqn{a = 1 - hi} to
  \eqn{b = 1 - lo} is computed by the trapezoidal rule, with linear interpolation at the limits (McClish 1989). Its
  largest value is \eqn{b - a} and that of the chance line \eqn{(b - a)(a + b)/2}; the standardised value
  \eqn{[1 + (A - chance)/(b - a - chance)]/2} is on the scale of the AUC and equals it for the whole range. With
  \code{focus = "sensitivity"} the same is done with the roles of cases and controls exchanged: the specificity is
  integrated over the sensitivities from \code{lo} to \code{hi}. The variance that McClish gives is that of binormal
  curves; for the empirical curve computed here use \code{interval = "bootstrap"}. The range is to be chosen before
  the data are seen. For time-dependent curves the same area is computed for the curve at each of the \code{times}
  (an extension: McClish defines it for a binary outcome). Where an estimator gives a curve that is not monotone
  (\code{"km"}, \code{"nne"}, the static definition), the area is integrated with sign along the path of the points,
  so that the whole range gives the reported AUC. The band, the simultaneous band and the validation refer to the AUC
  only.

  The bootstrap draws subjects, or whole clusters, with replacement; estimated censoring weights are estimated again in
  every sample and supplied weights are resampled. Predicted risks of fitted models are resampled with the subjects
  without refitting, so these intervals describe the sampling of the evaluation data, not of the fit (use
  \code{validation} for the optimism of the fit). The interval of a cut-off contains the variation of its selection
  (Fluss et al. 2005). Percentile intervals of the smoothed incident estimators include their smoothing bias.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(1)
n <- 200
d <- data.frame(x = rnorm(n), z = rnorm(n))
t0 <- rexp(n, exp(d$x)); cc <- rexp(n, 0.5)
d$time <- pmin(t0, cc)
d$status <- as.integer(t0 <= cc)
r <- roc_curve(list(x = "x", z = "z"), time = "time", status = "status", data = d, times = c(0.5,
  1))
r
plot(r, time = 1)
plot(r, what = "auc")
## incident cases: AUC(t) over follow-up and the concordance index
i <- roc_curve(d$x, time = d$time, status = d$status, definition = "incident",
               estimator = "schoenfeld", span = 0.6)
i
plot(i, what = "auc")
## incident cases and static controls
s <- roc_curve(d$x, time = d$time, status = d$status, definition = "static", tau = 1.5)
s
plot(s, what = "auc")
## bootstrap intervals and pointwise band; simultaneous band of AUC(t)
b <- roc_curve(d$x, time = d$time, status = d$status, times = 1, cutoff = c("youden", "topleft"),
               interval = "bootstrap", band = "pointwise", B = 200, seed = 1)
b
plot(b)
plot(roc_curve(d$x, time = d$time, status = d$status, times = c(0.25, 0.5, 0.75, 1),
               band = "simultaneous", seed = 1), what = "auc")
## validated AUC of a model
f <- function(data) cox(Event(time, status) ~ x + z, data = data)
roc_curve(f(d), data = d, times = 1, fit = f, validation = "cv", seed = 1)
## a binary outcome
y <- rbinom(n, 1, plogis(d$x))
roc_curve(d$x, outcome = y, cutoff = c("youden", "sens"), target = 0.9)
## partial area for specificities of at least 0.8, with bootstrap intervals
q <- roc_curve(list(x = d$x, z = d$z), outcome = y, partial = c(0.8, 1), interval = "bootstrap",
               B = 200, seed = 1, cutoff = NULL)
q
plot(q)
## the same range for the curves at two times
roc_curve(d$x, time = d$time, status = d$status, times = c(0.5, 1), partial = c(0.8, 1),
  cutoff = NULL)
## smoothed curves of a binary outcome: binormal (maximum likelihood) and kernel
plot(roc_curve(list(x = d$x, z = d$z), outcome = y, smooth = "binormal"))
k <- roc_curve(d$x, outcome = y, smooth = "kernel", interval = "bootstrap", B = 200, seed = 1)
k
plot(k)
## analytic band, confidence rectangles at two thresholds and the partial area of the kernel curve
a <- roc_curve(d$x, outcome = y, smooth = "kernel", band = "pointwise", thresholds = c(0, 1),
  cutoff = NULL,
               partial = c(0.8, 1))
a
plot(a)
plot(a, band = FALSE, intervals = FALSE)
plot(a, title = "Marker", caption = NULL, legend = FALSE, reference = FALSE, col = "black")
}
\references{
Blanche P, Dartigues JF, Jacqmin-Gadda H (2013). \emph{Statistics in Medicine} 32:5381-5397.

Fluss R, Faraggi D, Reiser B (2005). \emph{Biometrical Journal} 47:458-472.

Perkins NJ, Schisterman EF (2006). \emph{American Journal of Epidemiology} 163:670-675.

Heagerty PJ, Lumley T, Pepe MS (2000). \emph{Biometrics} 56:337-344.

Heagerty PJ, Zheng Y (2005). \emph{Biometrics} 61:92-105.

Saha P, Heagerty PJ (2010). \emph{Biometrics} 66:999-1011.

McClish DK (1989). \emph{Medical Decision Making} 9:190-195.

Metz CE, Herman BA, Shen JH (1998). \emph{Statistics in Medicine} 17:1033-1053.

Zou KH, Hall WJ, Shapiro DE (1997). \emph{Statistics in Medicine} 16:2143-2156.

Cai T, Pepe MS, Lumley T, Zheng Y, Jenny NS (2003). \emph{UW Biostatistics Working Paper Series}, Paper 188.

All references: \code{sx_references("roc_curve")}.
}
\seealso{
\code{\link{assess}}, \code{\link{decision_curve}}, \code{\link{risk_input}}.
}
