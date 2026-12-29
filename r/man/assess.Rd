\name{assess}
\alias{assess}
\alias{RiskAssessment}
\title{Evaluate predicted risks}
\usage{
assess(
  x,
  time = NULL,
  status = NULL,
  data = NULL,
  times = NULL,
  cause = NULL,
  measures = "auto",
  groups = 10L,
  level = 0.95,
  thresholds = seq(0, 0.5, by = 0.01),
  predict = NULL,
  score = NULL,
  censoring = NULL,
  check_censoring = TRUE,
  landmark = NULL,
  cindex_method = c("harrell", "uno"),
  cindex_tied_censoring = c("control", "exclude"),
  tau = Inf,
  fit = NULL,
  validation = c("none", "cv", "bootstrap"),
  folds = 5L,
  B = 200L,
  seed = NULL,
  rng = c("R", "core"),
  cluster = NULL,
  beyond = c("warn", "drop"),
  weights = NULL,
  calibration_band = 0L,
  se = c("estimated", "conservative"),
  by = NULL,
  cutoffs = NULL,
  outcome = NULL
)
}
\arguments{
\item{x}{a fitted model of the package or of another package, a model written by the user (see the section on models that are not of this package), a
\code{\link{risk_input}} object, or a (named) list of them. A source without a name is named by its class. With \code{outcome} also a vector of
predicted probabilities, or a matrix or data frame with one source in each column.}

\item{time, status}{follow-up time and status (0 = censored, 1..K = cause) as vectors, or the names of columns of
\code{data}. May be omitted when \code{x} contains a fitted model (taken from its formula and \code{data}).}

\item{data}{the data frame the models predict for (the evaluation sample). For a fitted model without \code{data}
the data of the fit are used (an apparent evaluation, optimistic). The subjects with a
missing value in a variable of any of the models are left out for every source, and a note gives their number (when the outcome is taken from a
model, or when \code{time} and \code{status} are given and every source is a model of this package).}

\item{times}{the horizons. Default: the times of the \code{risk_input} objects (common ones), otherwise the quartiles
of the event times of the cause.}

\item{cause}{the cause of interest (for \code{risk_input} sources the cause they carry).}

\item{measures}{\code{"auto"} (default) or any of \code{"brier"}, \code{"ibs"} (integrated Brier score, needs two or more
\code{times}), \code{"auc"}, \code{"calibration"}, \code{"slope"},
\code{"decision"}, \code{"roc"}, \code{"cindex"}, \code{"d"}, \code{"threshold"}: give one or several to compute only those (for example
\code{measures = "brier"}); the default chooses the measures that suit the data and reports those it skipped.
Only the measures asked for are printed. The per-time table holds the Brier score, the AUC, calibration and the slope;
\code{as.data.frame(x, what = )} gives the other blocks, and when only such measures were asked for,
\code{as.data.frame(x)} returns the first of them. \code{plot(x)} draws the first figure these measures allow (the
distribution of the predicted risks when there is no other).}

\item{groups}{number of risk groups of the calibration table.}

\item{level}{confidence level.}

\item{thresholds}{risk thresholds of the decision curve.}

\item{predict}{how to get the predicted risks of a source that is not a model of this package and not a
\code{risk_input} object: a \code{function(object, newdata, times, cause)} that returns a matrix with one row per
subject (in the order of \code{data}) and one column per time, the probability that the event (competing risks: the
cumulative incidence of the cause) has occurred by that time; it may name fewer arguments. One function for all sources
or a list named like the sources. Without it, see the section on models that are not of
this package.}

\item{score}{the risk score of the concordance index when it cannot be found: a numeric vector (one per subject, larger =
higher risk) or a \code{function(object, newdata)}, one for all sources or a list named like the sources. Found
automatically for \code{cox()}, \code{fg()} and \code{csc()} fits of this package and \code{coxph}/\code{cph} objects (the
linear predictor).}

\item{censoring}{how the inverse probability of censoring weights of the Brier score and the AUC are made.
\code{NULL} or \code{"km"} (default): the Kaplan-Meier estimate of the censoring distribution, valid when censoring does
not depend on covariates. A one-sided formula such as \code{~ age + sex} (or \code{~ age + strata(centre)}): a Cox model
for the censoring time on those columns of \code{data} (Gerds and Schumacher 2006), for censoring that depends on covariates;
\code{~ strata(centre)} alone gives the Kaplan-Meier estimate within strata; \code{cluster()}, \code{frailty()}, \code{tt()}, \code{offset()} and \code{.}
are refused there. Or the weights themselves, from your own
censoring model: a matrix with one row per subject and one column per time (\code{1/G(T_i-)} for a subject with an event
by the time, \code{1/G(t)} for one still at risk after it, 0 for one censored before it), or a
\code{function(data, times, time, status)} returning such a matrix.}

\item{check_censoring}{\code{TRUE} (default): with the Kaplan-Meier weights and \code{data}, test whether censoring depends on
the columns of \code{data} (at most 30) and say so in a note when it does. Columns that are the outcome, that have one value for each
status (the status under another coding) or that number the subjects are not used.}

\item{landmark}{\code{NULL} (default) or one time \eqn{s}: evaluate the risk in the window after \eqn{s} of the subjects still
event-free and under observation at \eqn{s}: those with time above \eqn{s} and, with delayed entry, entry at or before
\eqn{s}. The time is counted from \eqn{s} and \code{times} are times since \eqn{s}. See the section on evaluation from a
later time.}

\item{cindex_method}{\code{"harrell"} (default) or \code{"uno"}: Harrell's concordance index, or Uno's censoring-weighted
version (Uno et al. 2011), which does not depend on the censoring distribution of the sample.}

\item{cindex_tied_censoring}{\code{"control"} (default) or \code{"exclude"}: whether a subject censored at the time of a case is
compared with it in the concordance index (argument \code{tied_censoring} of \code{\link{cindex}}).}

\item{tau}{for the concordance index, only pairs whose first time is at most \code{tau} are used (default \code{Inf}: all);
a finite \code{tau} is recommended with \code{cindex_method = "uno"} when the late follow-up is thin.}

\item{fit}{for validation by refitting: a function \code{function(data)} that fits the model to a training set and returns a model that
\code{assess()} accepts (a model of this package, or of another package with \code{predict =}), or a list of such functions named like the
sources. Used only with \code{validation}. \code{NULL} (default): a fitted model of this package is refitted from its stored
call. The call is first evaluated on \code{data} and is used only when it gives back the predictions of the model; otherwise
(data that are not those of the fit, objects of the call that are not available, a random method without a seed, an argument
with one value per row such as a vector of weights) the validation stops and asks for \code{fit}. A selection of covariates made
before the model was fitted is not repeated; to validate it, give \code{fit} with the selection inside.}

\item{validation}{\code{"none"} (default), \code{"cv"} (K-fold cross-validation with pooled out-of-fold risks) or \code{"bootstrap"}
(optimism-corrected bootstrap). Both refit the model with \code{fit} and report, apparent and validated, those of the Brier
score (with IPA), the AUC, O/E and ICI (\code{"calibration"}), the calibration slope, D and \eqn{R^2_D}, the concordance index
and the sensitivity, specificity and predictive values at \code{cutoffs} that \code{measures} asks for (the last in
\code{as.data.frame(x, what = "validation_threshold")}). The validated value is the one of the pooled out-of-fold risks, or the
apparent value minus the mean bootstrap optimism over the replicates in which it is defined, missing when fewer than half are (Efron 1983; Harrell et al. 1996; the .632+ correction is not used, as it is
defined for a prediction-error loss, not for an index of discrimination). D and the concordance index use the linear predictor of
each refitted model; the bootstrap does not use clusters in these statistics. No published study validates the correction for
these measures with censored data, and a note says so. A request for none of these stops.}

\item{folds, B}{number of folds of the cross-validation (no effect otherwise), number of bootstrap replicates (no effect without them). The folds are stratified by the event
status, as in \code{\link{compare_models}}; with \code{cluster} they keep whole clusters.}

\item{seed, rng}{seed of the folds and of the bootstrap, and the generator (\code{"R"}: set by \code{set.seed()} when \code{seed} is
\code{NULL}; \code{"core"}: needs a whole-number seed).}

\item{cluster}{\code{NULL}, a column of \code{data} or a vector: subjects of one cluster are dependent. Standard errors, intervals and p-values then use influence functions summed within clusters (Liang and Zeger 1986; Lin and Wei 1989); in the validation by refitting whole clusters are kept together in the folds and resampled in the bootstrap.}

\item{beyond}{what to do with \code{times} beyond the last observed time, where no subject is under observation and the censoring weights
cannot be estimated: \code{"warn"} (default) computes them and gives a warning and a note with the reason (the values there are not
interpretable, the other times are not affected, and the integrated Brier score is flagged as contaminated); \code{"drop"} evaluates only
the times inside the follow-up, without a warning (a note lists the times left out).}

\item{weights}{case weights, one per subject: a column of \code{data} or a vector (a column name is needed when subjects with missing values in the model are left out). Every measure is the one of the data set in which subject \eqn{i} is repeated \code{weights[i]} times (exact for whole-number weights), including the Kaplan-Meier estimate of the censoring distribution; weights of a sampling design (the inverse of the inclusion probability) estimate the measures of the population. The standard errors use the influence functions, with the weights as part of each subject's data (an extension of the cited estimators, validated against repeated rows and by Monte Carlo). The grouped calibration table forms its risk groups from equal numbers of subjects.}

\item{calibration_band}{number of bootstrap replicates of a pointwise percentile band for the smooth calibration curve (0, the default: no band; otherwise at least 20; 200 is usual). Whole clusters are resampled when \code{cluster} is given; the seed is \code{seed}/\code{rng}. The band is an application of the percentile bootstrap to the curve of Austin et al. (2020) and is offered without a published study of its coverage; a note says so.}

\item{se}{how the standard errors of the Brier score, the AUC, the integrated Brier score and their differences treat the censoring weights: \code{"estimated"} (the default) includes the estimation of the censoring distribution in the influence function (Blanche et al. 2013; equal to \code{riskRegression::Score(conservative = FALSE)}); \code{"conservative"} takes the weights as known, which gives larger values (\code{riskRegression::Score(conservative = TRUE)}). The same holds for a Kaplan-Meier model within strata and for a Cox model of the censoring time (\code{censoring = ~ strata(g)} or \code{~ x1 + x2}); weights supplied by the user (a matrix or function) are taken as known. With \code{weights} or \code{cluster} the estimated form is an extension (checked against repeated rows and a bootstrap that re-estimates the weights).}

\item{by}{the measure that names the reference model of the differences between sources: \code{"brier"}, \code{"auc"} or
\code{"ibs"}, one of the computed \code{measures}; \code{NULL} (default): the first of the Brier score, the integrated
Brier score and the AUC that is computed. The reference is chosen at every time (\code{"ibs"}: once, over all times).}

\item{cutoffs}{risk values in \eqn{[0, 1]} for \code{measures = "threshold"} (required there, refused otherwise): at each time and cutoff the sensitivity, specificity,
positive and negative predictive value of calling a subject positive when the predicted risk is at least the cutoff, with percentile bootstrap intervals
(\code{B} replicates, \code{seed}/\code{rng}, whole clusters when \code{cluster} is given). The values are those of the cumulative/dynamic ROC curve of
\code{\link{roc_curve}} (Heagerty et al. 2000; Blanche et al. 2013 with competing risks); the predictive values use the prevalence of the sample.
No published study validates the coverage of the interval for these values, and a note says so.}

\item{outcome}{\code{NULL} (default), or a binary outcome in place of \code{time} and \code{status}: 0/1, logical or a factor with two levels (the second level is the
case), as a vector or the name of a column of \code{data}. No missing values. See the section on a binary outcome.}
}
\value{
An S7 object of class \code{RiskAssessment}: \code{table} (a row per source and time), \code{calibration},
  \code{decision}, \code{concordance}, \code{integrated}, \code{roc}, \code{slope}, \code{dstat}, \code{threshold} and \code{validation} (\code{NULL} where
  not computed), \code{outcome} (\code{NULL} unless the outcome is binary), \code{measures}, \code{skipped} (measure and reason) and \code{notes}. \code{print()}, \code{summary()}, \code{as.data.frame()} and
  \code{plot()} with six figures.
}
\description{
One entry point for the evaluation of predicted risks of an event, or of the cumulative incidence of a cause with
competing risks, by chosen times: the Brier score with the index of prediction accuracy, the time-dependent AUC,
calibration (observed against predicted risk in groups, the observed/expected ratio and the integrated calibration
index), net benefit for decisions and the concordance index. The sources can be models fitted by this package or
predictions from anywhere (\code{\link{risk_input}}), one or several; with several, the differences from the best
source are tested. With \code{measures = "auto"} the function chooses the measures that suit the data and the input
and says which it skipped and why.

\strong{Use it when} the report asks how well risk predictions work at the horizons that matter: for one event type or
one cause with competing risks, under right censoring, for models of this package, of other packages, or for risks given
as numbers; with delayed entry, from a landmark time (\code{landmark}). For a binary outcome that is known for every subject (no time and
no censoring) give \code{outcome} and the predicted probabilities: \code{assess(p, outcome = y)}.

\strong{Use something else when} competing models are to be fitted and cross-validated in one step
(\code{\link{compare_models}}, \code{\link{model_scan}}), a single number is needed (\code{\link{brier_score}},
\code{\link{auc_t}}, \code{\link{cindex}}), or ROC curves of a marker are the subject (\code{\link{roc_curve}}).
}
\details{
\strong{What \code{"auto"} chooses.} The Brier score, the AUC and calibration are always chosen: they evaluate the
predicted risk at each horizon and handle censoring and competing risks (Graf et al. 1999; Gerds and Schumacher 2006;
Blanche et al. 2013; Gerds et al. 2014). The decision curve is chosen when there is a single horizon. The concordance
index measures how well a score that does not depend on time ranks the subjects over the whole follow-up. Such a score
exists for a Cox, Fine-Gray or cause-specific Cox model (its linear predictor; for \code{\link{csc}} that of the model of the
cause, which ranks the cause-specific hazard and need not order the cumulative incidences) or when you give one (\code{score = });
a predicted risk at a time is a different quantity and the concordance index of it is not proper (Blanche et al. 2019).
So \code{"auto"} gives the concordance index only when every source has such a score; otherwise it says so and how to supply
one, and \code{measures = "cindex"} uses the risk at the first time as the score, with a note. A measure that cannot be
computed (no events by a time) is skipped with the reason.

\strong{Choosing the measures.} \code{measures} takes the measures of its description, alone or together, and only those are computed and shown; the censoring weights are
made once and shared. Asking for a measure that \code{"auto"} would skip is allowed and comes with a note (the decision curve
of several horizons is drawn at the last one).

\strong{Landmark evaluation.} With \code{landmark = s} the assessment is conditional on being event-free and observed at
\eqn{s} (van Houwelingen 2007): the subjects with \code{time > s} are kept, their time is counted from \eqn{s} and the
censoring weights are estimated on them. The same call evaluates the three landmark supermodels at the landmark \eqn{s}
(default \code{times}: the window of the fit).

\strong{Reading the measures.} Lower is better for the Brier score (0 is perfect; compare it with the \code{null model} column, the
score of giving everyone the same risk) and for the calibration errors ICI, E50 and E90 (0 is perfect). Higher is better for the
index of prediction accuracy (IPA, 0 = no better than the null model, negative = worse), for the AUC and for the concordance
index (1 is perfect, 0.5 is no better than chance) and for the net benefit of the decision curve (a source helps where its curve
is above treating everyone and treating no one). The observed/expected ratio (O/E) should be close to 1: below 1 the risks are
predicted too high, above 1 too low. A difference between sources is tested against the one with the lowest Brier score: a positive
Brier difference means worse than that reference. The printed output repeats this under each table.

\strong{Sensitivity, specificity and predictive values.} With a cutoff \eqn{c} a subject is called positive when the predicted risk is at least \eqn{c}, and a case is a subject who has the event
of interest by the time \eqn{t}. \emph{Sensitivity} is the probability of being called positive among the cases (the share of cases found), \emph{specificity} the probability of
being called negative among the non-cases (the share of non-cases cleared). The \emph{positive predictive value} (PPV) is the probability of being a case among those called
positive (of the subjects who would be treated, the share who needed it), the \emph{negative predictive value} (NPV) the probability of being a non-case among those called negative.
Sensitivity and specificity do not depend on how frequent the event is, the predictive values do: a model with the same sensitivity and specificity has a lower PPV and a higher
NPV where the event is rarer. A lower cutoff raises sensitivity and NPV and lowers specificity and PPV. Subjects censored before \eqn{t} are handled by the inverse probability
of censoring weights, and with competing events a subject with another cause by \eqn{t} is a non-case. A predictive value is missing when nobody is on its side of the cutoff.

\strong{Further measures.} \code{"ibs"} is the integrated Brier score over the given \code{times} (Graf et al. 1999; the trapezoid
average of the Brier score, chosen by \code{"auto"} when there are two or more times); its standard error is the average of the influence functions of the Brier scores (see \code{se}). \code{"roc"} is the time-dependent ROC curve at one time (Blanche et al. 2013), whose area is the AUC; draw it with
\code{plot(fit, what = "roc")}. \code{"slope"} (asked for explicitly) is the calibration slope at each time: the coefficient of the
complementary log-log of the predicted risk in a Fine-Gray model (a Cox model without competing events), 1 = right scale; with competing
events no accepted published definition exists, and the output says so in a note. \code{"d"} (asked for explicitly) is the Royston-Sauerbrei
\eqn{D} and \eqn{R^2_D} of the prognostic index of each source (Collett 2015, sec. 3.12.1): \eqn{D = \sqrt{8/\pi}} times the coefficient of the normal scores of the
index in a Cox model, \eqn{R^2_D = V/(V + \pi^2/6)} with \eqn{V = \pi D^2/8}, with the Wald interval of that coefficient; it is defined for one type of event only (a message otherwise) and
not with \code{weights} or \code{cluster}; it does not depend on \code{times}. \code{plot(fit, what = )} draws \code{"calibration"}
(risk groups and the smooth curve), \code{"brier"} and \code{"auc"} over time, \code{"roc"}, \code{"risk"} (distribution of the predicted
risks) and \code{"decision"}; each plot carries a note on how to read it as its default caption. Every text is an argument
(\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}: the package text when not given, a string to replace
it, \code{NULL} to remove it) and every layer can be switched off without computing again (\code{legend}, \code{reference}: the
diagonal, the null model or the chance level; \code{interval}: the bars at each time; \code{band}: the bootstrap band of the
calibration curve; \code{points}: its risk groups; \code{smooth}: the smooth curve itself); \code{col}, \code{lty} and \code{lwd} give the colours, line types and line width.

\strong{Sources and what is checked.} A source is a model of this package, a \code{risk_input} object, or a model of
another package. If \code{assess()} cannot get predictions from an object, or the predictions have the wrong shape (not
one row per subject and column per time), are not probabilities, contain missing values or decrease with time like survival
probabilities, it stops (or warns) with a message that says what was found and how to give the risks yourself
(\code{predict = } or \code{risk_input()}). \code{status} may be a factor (first level = censored), a logical or
numbers 0, 1, 2, ....

\strong{Evaluate on new data.} Flexible models (random forests, boosting) evaluated on the data they were fitted to look much
better than they are; give \code{data} that were not used to fit the model.

\strong{Censoring.} The measures weight by the inverse probability of censoring estimated by the Kaplan-Meier
estimator of the censoring distribution; this is valid when censoring does not depend on covariates.
}
\section{Models that are not of this package}{

\code{assess()}, \code{\link{compare_models}} and \code{\link{model_scan}} read the risk of such a model in the same way, by the first of these that exists:
\enumerate{
  \item the function in \code{predict} (\code{assess()} only), or the one registered for its class with \code{\link{assess_register}};
  \item \code{riskRegression::predictRisk()}, for \code{coxph}, \code{cph}, \code{psm}, \code{survreg}, \code{CauseSpecificCox}, \code{FGR}, \code{rfsrc}, \code{ranger} and
    others; \code{coxph} and \code{flexsurvreg} need no other package than their own (a \code{coxph} without
    \code{x = TRUE} is refused when the data it was fitted to are gone or have changed);
  \item a method \code{predict(object, newdata, times, cause)} of its class that returns the risk (one row per subject, one column per time): the way for a
    model written by the user.
}
The most specific class of the object decides. A model without a time is never taken in silence: \code{glm} is evaluated at one time only, with a warning,
because its probability is that of the outcome it was fitted to, and a class whose \code{predict()} has no argument \code{times} (\code{lm}, \code{nnet}, \code{glmnet}) is
refused. For a model that gives only a linear predictor or a score, put the score in a column \code{lp} of the training and of the evaluation data, fit
\code{cox(Event(time, status) ~ lp)} to the training data and assess that fit; for the ranking alone use \code{\link{cindex}} or \code{\link{roc_curve}}.

Three mistakes are named by a warning and a note: an AUC whose whole interval is below 0.5 or predictions that fall with time (survival probabilities given
as risks), a \code{status} that has only the values 1 and 2 (1 = censored, 2 = event in some programs), and a model fitted with one type of event that is
evaluated on an outcome with competing events, whose risk is too high as a cumulative incidence (Austin et al. 2016).
}

\section{Evaluation from a later time (\code{landmark = }) and delayed entry}{

With delayed entry (\code{Event(time, status, entry = )}) subjects are not observed from time 0, so measures from time 0
cannot be computed and \code{assess()} stops; give \code{landmark = s}. The measures then describe the prediction, made at
\eqn{s} for a subject event-free at \eqn{s}, of the event in the following time.
\itemize{
  \item A model of SurvX fitted to the whole follow-up gives \eqn{(F(s+t) - F(s))/(1 - F(s))}; with competing events
    \eqn{(F_c(s+t) - F_c(s))/(1 - \sum_k F_k(s))}, which needs every cause: \code{csc()}, a joint or constrained
    \code{directcif()} or a competing-risks \code{rforest()}. \code{fg_path()} and weighted \code{directcif()} model one
    cause and are refused there; \code{cifreg_binom()} and \code{pseudo_glm()} are refused.
  \item \code{fg()} also models one cause. For it the other causes are fitted by \code{fg()} with the same formula on the
    data of the model, and the incidences of all causes are made coherent (\code{\link{cif_coherent}}); a note says so.
    This is an extension. \strong{What is scored is then this set of Fine-Gray models, not the model of the one cause
    alone}, and the models of the other causes can be wrong where the given one is right: proportional subdistribution
    hazards cannot hold exactly for every cause. In a simulation (\code{validation/landmark_entry/mc_fg.R}) in which the
    model of cause 1 was true, its risk from time 0 had an error of at most 0.003 and the risk after time \eqn{s} of up
    to 0.02 at extreme covariate values; where no cause followed a Fine-Gray model, the errors were 0.09 from time 0 and
    0.19 after \eqn{s} (\code{csc()}: 0.01). The stored call must give the model back on the data of the fit.
  \item Landmark supermodels (\code{landmark(..., model = )}) give the risk in their own window and need \code{time} and
    \code{status}. A \code{predict =} function must give the risk in the window. \code{risk_input()} objects carry no entry
    times: with delayed entry give the data of the subjects who entered by \eqn{s} only.
  \item \code{time} and \code{status} may be left out when a model names them in \code{Event()}; \code{data} holds the
    covariate values at \eqn{s}. Entry times are taken from the \code{Event()} of the first model that names them.
  \item Assumptions: entry is independent of the event time given survival to entry (independent left truncation); where
    entry depends on covariates, the subjects at \eqn{s} have another covariate mix than the population, and the measures
    describe these subjects. Censoring as elsewhere.
  \item Source: the evaluation of subjects at risk at \eqn{s} is that of van Houwelingen (2007), sec. 2, who excludes
    left truncation there; its use with delayed entry is an extension, checked by simulation with a known truth
    (\code{validation/landmark_entry}: bias of the Brier score and of the AUC within the Monte Carlo error, coverage of the
    95\% intervals 0.94 to 0.96).
  \item \code{validation = "cv"} or \code{"bootstrap"} is not available with \code{landmark}; use
    \code{\link{compare_models}(landmark = )} for cross-validation.
}
}

\section{A binary outcome}{

With \code{outcome} the sources predict the probability of the case, and the outcome of every subject is known: there is no time and no censoring. The measures are the
Brier score with the index of prediction accuracy, the AUC with its variance and paired tests (DeLong et al. 1988), calibration, the calibration slope with the
calibration in the large, the decision curve and the ROC curve (\code{"auto"}: all of these), and \code{"threshold"} with \code{cutoffs}.

\emph{Calibration} uses logistic models of the outcome. The smooth curve, with ICI, E50 and E90, is that of a restricted cubic spline (3 knots) of the logit of the
predicted probability (Austin et al. 2020). The \emph{calibration slope} is the coefficient of that logit: 1 is the right scale, below 1 the predictions are too extreme (the usual sign of
overfitting). The \emph{calibration in the large} is the intercept when the slope is fixed at 1: 0 is right, below 0 the probabilities are too high on average (Steyerberg et al.
2004). Do not use a constant time with \code{time} and \code{status} instead: the calibration curve is then that of a proportional hazards model, which does
not fit a binary outcome well.

\emph{Sources.} A vector of probabilities, a \code{risk_input} object with one time, or a model with \code{data}: \code{glm} with a binomial family, \code{rms::lrm},
\code{rpart}, \code{randomForest}, \code{ranger(probability = TRUE)}, \code{caret::train}, classes with a method for \code{riskRegression::predictRisk}, a class registered with
\code{\link{assess_register}}, and any other with \code{predict = function(object, newdata)}. Models of a time to an event are refused.

\emph{Arguments.} \code{time}, \code{status}, \code{times}, \code{cause}, \code{score}, \code{censoring}, \code{check_censoring}, \code{landmark}, \code{cindex_method},
\code{cindex_tied_censoring}, \code{tau}, \code{beyond} and \code{se} belong to a time to an event and are refused with \code{outcome}; so are the measures \code{"ibs"},
\code{"cindex"} (the concordance index of a binary outcome is its AUC) and \code{"d"}. \code{weights}, \code{cluster}, \code{by}, \code{calibration_band} and \code{validation} (with
\code{fit}) work as for a time to an event. The tables have no column \code{time}, the slot \code{slope} holds the calibration in the large, and the slot \code{outcome} the name of
the outcome and how its case is written.
}

\section{Interpreting the result}{

Read each table with its direction, printed above it. For example: \emph{Brier 0.180 against 0.181 for the null model, IPA
0.005} means that the model removes 0.5\% of the prediction error of giving every subject the same risk; \emph{AUC 0.55}
means that a subject with the event by that time has the higher predicted risk in 55\% of the pairs; \emph{O/E 1.20} means
20\% more events were observed than predicted; \emph{ICI 0.01} means predicted and calibrated risks differ by 1 percentage
point on average. None of these is a causal effect, and measures computed on the data of the fit are optimistic (see
\code{validation}).
}

\section{Messages and common problems}{

\describe{
  \item{\code{give time and status (time = , status = ): ...}}{\code{risk_input()} objects and models of other packages do
    not carry the outcome.}
  \item{\code{element ... of x is a table or vector of numbers: it needs its times}}{wrap it with
    \code{\link{risk_input}(risk, times = )}.}
  \item{\code{with outcome = (a binary outcome) there is no time and no censoring ...}}{leave the named arguments out, or give \code{time} and
    \code{status} in place of \code{outcome}.}
  \item{\code{the predictions are not probabilities}}{give the probability of the case, not a linear predictor.}
  \item{\code{element ... of x is the result of km() ...}}{curves by group predict no risk for each subject; give a
    regression model or a \code{risk_input()} object.}
  \item{\code{validation: ... cannot be refitted from its stored call}}{see \code{fit}.}
  \item{\code{the data have delayed entry ...}}{measures from time 0 are refused; give \code{landmark = s}.}
  \item{\code{landmark = s: only n of N subjects are still at risk ...}}{choose an earlier \eqn{s}; at least 20 are needed.}
  \item{\code{risk must be probabilities in [0, 1]}}{give risks (cumulative incidences), not linear predictors or
    percentages.}
  \item{\code{the sources need different names (name the list)}}{name the elements of \code{x}.}
  \item{\code{measures = "ibs" needs two or more times}}{the integrated Brier score averages over times.}
  \item{\code{every time is beyond the last observed time}, or the warning \code{assess(): ...}}{choose \code{times}
    within the follow-up; see \code{beyond}.}
  \item{A note that censoring depends on covariates}{give a model for the censoring distribution in
    \code{censoring}.}
  \item{\code{Measures not computed}}{the measure does not suit the data or the input; the reason is printed with it.}
}
}

\section{Works with}{

\code{x} takes models of the package, \code{\link{risk_input}} objects and models of other packages. The result has
\code{print()}, \code{summary()}, \code{as.data.frame()} (\code{what = } for the further blocks), \code{plot()},
\code{ggplot2::autoplot()}, \code{\link{sx_references}} and \code{\link{report}(x, file)} (one HTML file with the summary, every figure, the
tables, the methods in words, the settings, the call and the references). It is not a model: \code{predict()} and \code{coef()} are not
defined, and it cannot be passed to \code{\link{compare_models}}, which needs a formula or the models themselves.
}

\section{Validation}{

The measures equal those of \code{riskRegression::Score} (Brier score, AUC), of \code{survival::survfit} (observed risk) and
of \code{survival::concordance} to rounding error; those of a binary outcome equal \code{riskRegression::Score}, \code{pROC}, \code{dcurves} and logistic models of
\code{stats::glm} to rounding error (the standard error of the slope to 1e-8, where the iterations of \code{glm} end); the comparisons are in the validation suite of the package (directory
\code{validation}).
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(2)
n <- 400
d <- data.frame(x = rnorm(n))
t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
fit <- fg(Event(time, status) ~ x, d)
assess(fit, data = d, times = c(1, 2))
## risks from elsewhere
p <- predict(fit, d, times = 2)[, 1]
assess(risk_input(p, times = 2, label = "external"), time = d$time, status = d$status)
## only one measure
assess(fit, data = d, times = c(1, 2), measures = "brier")
## a binary outcome, without time: probabilities, and a logistic model with them
d$y <- rbinom(n, 1, plogis(-0.5 + d$x))
p <- plogis(-0.4 + 0.8 * d$x)
a <- assess(list(rule = p, logistic = glm(y ~ x, binomial, d)), outcome = "y", data = d)
a
plot(a, what = "calibration")
## a landmark supermodel, evaluated at landmark 1 for the window of 2 after it
lm <- landmark(Event(time, status) ~ x, d, landmarks = c(0.5, 1, 1.5), horizon = 2, model = "fg")
assess(lm, time = d$time, status = d$status, data = d, landmark = 1, measures = c("brier", "auc"))
}
\references{
Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic classification schemes for
survival data. Statistics in Medicine 18:2529-2545.

Austin PC, Lee DS, Fine JP (2016) Introduction to the analysis of survival data in the presence of competing risks.
Circulation 133:601-609.

Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year predicted risks.
Biostatistics 20:347-357.

Austin PC, Harrell FE, van Klaveren D (2020) Graphical calibration curves and the integrated calibration index (ICI) for
survival models. Statistics in Medicine 39:2714-2742.

Steyerberg EW, Borsboom GJJM, van Houwelingen HC, Eijkemans MJC, Habbema JDF (2004) Validation and updating of predictive
logistic regression models: a study on sample size and shrinkage. Statistics in Medicine 23:2567-2586.

All references: \code{sx_references("assess")}.
}
\seealso{
\code{\link{risk_input}}, \code{\link{brier_score}}, \code{\link{auc_t}}, \code{\link{calibration}},
  \code{\link{decision_curve}}, \code{\link{cindex}}, \code{\link{compare_models}}, \code{\link{roc_curve}}, \code{\link{report}}
}
