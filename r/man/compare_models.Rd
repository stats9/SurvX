\name{sx_model}
\alias{sx_model}
\alias{compare_models}
\title{Compare models by cross-validated prediction}
\usage{
sx_model(model, ..., name = NULL)

compare_models(
  formula,
  data,
  models = NULL,
  times,
  cause = 1L,
  folds = 5L,
  seed = NULL,
  rng = c("R", "core"),
  groups = 10L,
  measures = "auto",
  se = c("estimated", "conservative"),
  by = NULL,
  cutoffs = NULL,
  landmark = NULL
)
}
\arguments{
\item{model}{the name of a fitting function of the package: \code{"cox"}, \code{"csc"}, \code{"fg"}, \code{"directcif"},
\code{"parsurv"}, \code{"cure"}, \code{"fg_path"}, \code{"rforest"}, \code{"cifreg_binom"} or \code{"pseudo_glm"}. The last two
model the risk at chosen times and are fitted at the \code{times} of the comparison, unless \code{time} (\code{times} for
\code{pseudo_glm()}) is given here; \code{cifreg_binom()} takes several times only with \code{exposure},
which is taken out of the formula of the comparison.}

\item{...}{arguments of that function, by name, for example \code{link = "PO"}. \code{formula}, \code{data}, \code{cause} and
\code{weights} are not given here: the first three come from \code{compare_models()}, and a vector of weights cannot follow
the folds.}

\item{name}{the name of the model in the tables. \code{NULL}: a name made from the model and its arguments.}

\item{formula}{\code{Event(time, status) ~ covariates}, given to every model. \code{strata()}, \code{cluster()},
\code{offset()} and \code{frailty()} are passed on; a model that cannot use a term is left out with a warning.}

\item{data}{a data frame. Rows with missing values in the variables of \code{formula} are removed (with \code{.}, of all columns).}

\item{models}{a list of models: each element is \code{sx_model()} or a named \code{function(formula, data)} that returns a
model of this package, a model of another package that \code{\link{assess}} knows (\code{coxph}, \code{CauseSpecificCox}, \code{rfsrc}, ...), or any fit whose class has a
method \code{predict(fit, newdata, times, cause)} giving the cumulative incidence or is registered with \code{\link{assess_register}}
(see the section on models that are not of this package in \code{\link{assess}}). A name of the list replaces
the name of the model. \code{NULL} (default): direct models with a Gompertz baseline (PH and PO links, joint and
weighted), with two or more causes the constrained PH model with a Weibull \eqn{G}, the Fine-Gray model and the
cause-specific Cox model.}

\item{times}{time horizons, positive; a time beyond the last observed time is computed with a warning, because it cannot be interpreted.}

\item{cause}{cause of interest, a whole number.}

\item{folds}{number of cross-validation folds (less than 2: apparent performance only). The folds are stratified by the
event status; with \code{cluster()} or \code{frailty()} they keep every cluster whole.}

\item{seed}{seed of the fold assignment: a whole number, or \code{NULL} (default) to take the
seed from the random numbers of the session (so that \code{set.seed()} before the call governs
the result). With \code{rng = "R"} and a number the state of the session's generator is left as
it was; with \code{rng = "core"} a whole number is required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{groups}{number of risk groups for the calibration error, 2 or more.}

\item{measures}{\code{"auto"} (default) or one or several of \code{"brier"} (Brier score with IPA), \code{"ibs"}
(integrated Brier score, needs two or more \code{times}), \code{"auc"} and \code{"calibration"} (calibration error,
O/E, ICI, E50, E90). \code{"auto"} takes all of them (\code{"ibs"} with two or more times) except \code{"d"}, which is asked
for explicitly: the Royston-Sauerbrei \eqn{D} and \eqn{R^2_D} (Collett 2015, sec. 3.12.1) of the predicted risk at each time as the prognostic index,
columns \code{d}, \code{d_lower}, \code{d_upper}, \code{r2_d}, \code{r2_d_lower}, \code{r2_d_upper} (and the same ending in \code{_cv}); one type of
event only, no clusters or frailty terms (a message otherwise), and no test of a difference between models. Only the measures asked
for are reported, printed and drawn. \code{"threshold"} (asked for explicitly, with \code{cutoffs}) gives the sensitivity, specificity, positive and
negative predictive value and the share of subjects with a predicted risk of at least the cutoff, at each time and cutoff, apparent and cross-validated
(\code{as.data.frame(x, what = "threshold")}); the models are read at the same risk cutoff, so a model whose risks are more spread calls more
subjects positive: compare the share of positives together with the other values. No interval and no test of a difference is given; for intervals
use \code{\link{assess}}.}

\item{se}{how the standard errors and p-values treat the censoring weights, as in \code{\link{assess}}:
\code{"estimated"} (default) includes the estimation of the censoring distribution (Blanche et al. 2013),
\code{"conservative"} takes the weights as known.}

\item{by}{the measure that names the best model, from which the differences are taken and by which the printed models are
ordered: \code{"brier"}, \code{"auc"} or \code{"ibs"}; it must be among \code{measures}. \code{NULL} (default): the first
of the Brier score, the integrated Brier score and the AUC that is computed. The best model is chosen at every time
(\code{"ibs"}: once, over all times) and separately for the apparent and the cross-validated measures. The
integrated Brier block keeps the model with the lowest integrated score as its reference.}

\item{cutoffs}{risk values in \eqn{[0, 1]} for \code{measures = "threshold"} (required there, refused otherwise), for example the risk at which a
treatment would be offered.}

\item{landmark}{\code{NULL} (default): the risk from time 0. One time \eqn{s}: the models are fitted to the whole
follow-up (of the training folds) and compared on the risk in the window after \eqn{s} of the subjects event-free and
under observation at \eqn{s}; \code{times} are then times since \eqn{s}. Needed with delayed entry. The window risk,
the models that can give it and the assumptions are those of \code{\link{assess}(landmark = )}; an extension of van
Houwelingen (2007), sec. 2, for delayed entry. The AIC of the fit table refers to the fit to the whole data.}
}
\value{
\code{compare_models()}: an S7 object of class \code{ModelComparison}. \code{x@table} has one row per model and time;
\code{x@fit} one row per model with \code{loglik}, \code{npar}, \code{aic} (only for a full likelihood of the data: joint and
constrained direct models, parametric and cure models), \code{converged} (the full-data fit), \code{folds_failed} and
\code{folds_not_converged}. A model that fails in a fold has \code{NA} cross-validated measures; the predictions of a fold
that did not converge are used and counted.

\code{sx_model()}: a \code{function(formula, data, cause)} of class \code{sx_model} that fits the model.
}
\description{
Fits a set of models to the same data and compares how well they predict the probability of the event, or with competing
risks the cumulative incidence of one cause. A model is one of this package, described by \code{sx_model()}, or any function
that fits a model with a \code{predict} method, so that models of other packages enter the same table. Every model is fitted
to the full data (apparent performance) and in K-fold cross-validation, with the same folds for all, and for each time the
Brier score, the index of prediction accuracy (IPA), the time-dependent AUC, the calibration error, the observed/expected
ratio and the integrated calibration index are reported, with standard errors and the paired difference of every model
from the best one.

\strong{Use it when} choosing among chosen models for predicting a risk; \code{\link{model_scan}} is the overview of all
suitable models of the package.

\strong{Use something else when} you want an overview of all suitable models with their checks (\code{\link{model_scan}}),
the evaluation of models already fitted or of risks computed elsewhere (\code{\link{assess}}), or a test of nested
models (\code{anova()}).
}
\section{Interpreting the result}{

\emph{Sensitivity, specificity and predictive values} (\code{measures = "threshold"}). With a cutoff \eqn{c} a subject is called positive when the predicted risk is at least \eqn{c}, and a case is a subject who has the event
of interest by the time \eqn{t}. \emph{Sensitivity} is the probability of being called positive among the cases (the share of cases found), \emph{specificity} the probability of
being called negative among the non-cases (the share of non-cases cleared). The \emph{positive predictive value} (PPV) is the probability of being a case among those called
positive (of the subjects who would be treated, the share who needed it), the \emph{negative predictive value} (NPV) the probability of being a non-case among those called negative.
Sensitivity and specificity do not depend on how frequent the event is, the predictive values do: a model with the same sensitivity and specificity has a lower PPV and a higher
NPV where the event is rarer. A lower cutoff raises sensitivity and NPV and lowers specificity and PPV. Subjects censored before \eqn{t} are handled by the inverse probability
of censoring weights, and with competing events a subject with another cause by \eqn{t} is a non-case.

Judge the models on the cross-validated columns (ending in \code{_cv}): lower Brier score and
calibration error, higher IPA and AUC are better. Apparent measures, computed on the data used for
fitting, favour complex models. Differences in the third decimal of the Brier score are usually
within noise; prefer the simpler model when the measures are close. AIC can be compared only among
models with a full likelihood of the same data (see Value).
}

\section{Messages and common problems}{

\describe{
  \item{\code{model '...' is left out: it could not be fitted: ...}}{the model failed on the full data; the reason of its
    function follows (for example a term it does not take, or a single-event model with competing risks).}
  \item{\code{no model could be compared. ...}}{every model was left out; the message gives the reason for each.}
  \item{\code{UNRELIABLE VALUES at time ...}}{a time beyond the last observed time; give times within the follow-up.}
  \item{\code{a term of the formula has no value in ... row(s)}}{a transformation such as \code{log(x)} is not defined for some rows.}
  \item{\code{fewer subjects than folds}, \code{fewer clusters than folds}}{give fewer \code{folds}.}
  \item{\code{failed in k fold(s)}}{the model failed in some training sets; its cross-validated columns are \code{NA}.
    Use fewer folds or a simpler model.}
  \item{\code{not converged in k fold(s)}}{the predictions of those folds are used; check the model before relying on them.}
  \item{\code{give a name to every function in the list}}{only \code{sx_model()} names itself.}
  \item{\code{it could not predict: the model was fitted for cause ...}, \code{... at time ... only}}{a model of one cause
    (\code{\link{fg}}, \code{\link{cifreg_binom}}, \code{\link{pseudo_glm}}, \code{\link{fg_path}}) or of one time
    (\code{cifreg_binom}) is never scored for another one; fit it with the \code{cause} and time that are compared.}
  \item{\code{a landmark model predicts from a landmark time ...}}{evaluate a landmark supermodel with
    \code{\link{assess}(landmark = )}.}
  \item{\code{"..." is not a measure here}}{\code{measures} takes the names above; O/E and ICI come with
    \code{"calibration"}, IPA with \code{"brier"}. The concordance index, the calibration slope, decision and ROC curves
    belong to one model: use \code{\link{assess}}.}
  \item{\code{with delayed entry the models are compared from a time s}}{give \code{landmark = s}.}
  \item{\code{it could not predict: landmark: ... needs the incidences of every cause}}{with competing events and
    \code{landmark}, a model of one cause (weighted \code{directcif}) is left out. \code{fg()} is kept: the other causes
    are fitted by \code{fg()} too, so its score is that of the set of Fine-Gray models (an extension that can be biased
    when some cause does not follow a Fine-Gray model; see \code{\link{assess}(landmark = )}).}
  \item{\code{predict() of this model gives values outside [0, 1] ...}}{the function returns something else than a probability,
    for example a linear predictor; return the cumulative incidence.}
  \item{\code{a causal forest ...}, \code{time_effects() describes ...}}{these results predict no risk of an event.}
}
}

\section{Works with}{

\code{sx_model()} covers \code{\link{cox}}, \code{\link{csc}} (also parametric), \code{\link{fg}},
\code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{fg_path}} (\eqn{\lambda} chosen again in
every training set) and \code{\link{rforest}}; it is also accepted by \code{model_scan(models = )}. A function may return
a model of any package with a \code{predict(fit, newdata, times, cause)} method. The result has \code{print},
\code{summary}, \code{plot}, \code{as.data.frame}, \code{\link{sx_references}} and \code{\link{report}(x, file)} (one HTML file with the summary,
the figures, the cross-validated and apparent measures, the methods in words, the settings, the call and the references).
}

\section{Columns of the table}{

Every measure is computed twice, from the predictions of the full-data fit (apparent) and from the
pooled out-of-fold predictions (columns ending in \code{_cv}): \code{brier}, \code{ipa}, \code{auc},
\code{calib_error} (see \code{\link{brier_score}}); \code{brier_se} and \code{auc_se}, standard
errors from influence functions (argument \code{se}; \code{"estimated"} agrees with
\code{riskRegression::Score(conservative = FALSE)}, \code{"conservative"} with \code{conservative = TRUE}),
with the 95\% intervals \code{brier_lower},
\code{brier_upper}, \code{auc_lower}, \code{auc_upper}; \code{oe}, \code{oe_lower}, \code{oe_upper},
the observed (Aalen-Johansen) over the mean predicted risk with its interval; \code{ici},
\code{e50}, \code{e90}, the smooth calibration measures of Austin, Harrell and van Klaveren (2020);
\code{brier_diff}, \code{brier_diff_se}, \code{brier_diff_p} and \code{auc_diff},
\code{auc_diff_se}, \code{auc_diff_p}, the paired difference from the model with the lowest Brier
score at that time (named in \code{reference} and \code{reference_cv}), its standard error and the
p-value of the test of no difference. With \code{cluster()} or \code{frailty()} the standard errors
are those of clustered data. The paired tests use the same subjects for every model, so
they are much more sensitive than comparing two intervals. Cross-validated differences are an
honest guide; their p-values are approximate because the pooled predictions are not independent.

The columns of a measure that was not asked for (\code{measures}) are absent. The integrated Brier score has one row per
model and is kept in \code{x@integrated} (\code{as.data.frame(x, what = "integrated")}): \code{ibs}, \code{ipa},
\code{se}, \code{lower}, \code{upper}, \code{diff} and \code{diff_p} against \code{reference}, each also with
\code{_cv}.
}

\section{Is a difference significant}{

The printed differences are those from the model with the lowest Brier score. \code{as.data.frame(x, what = "differences")}
gives every pair of models for the Brier score, the AUC and the integrated Brier score, cross-validated (\code{data = "cv"})
and apparent: the difference (model minus the reference of the pair, the one with the lower Brier score), its standard
error, the p-value of the paired test and the p-value adjusted for the number of pairs (Holm 1979). Two models with the same
predictions (for example \code{\link{cox}} and \code{\link{fg}} with one event type) differ by rounding only: a difference and a
standard error of at most 1e-10 are set to 0, the p-value is missing and \code{the same} is printed. Measures of
calibration have no test of a difference. When one model is a special case of another (the same family with more terms, or
a more general distribution) and both have a likelihood, the likelihood-ratio test of the full-data fits is printed and is
returned by \code{as.data.frame(x, what = "lr")}; use it for such pairs, because the paired tests of performance
measures are unreliable for nested models fitted to the same data. It is not made for \code{\link{fg}} and weighted
direct models (pseudo-likelihood) or with \code{cluster()} or \code{frailty()}.

The concordance index (\code{\link{cindex}}) is deliberately not reported: it is not a proper
measure for risks at a time horizon (Blanche, Kattan and Gerds 2019), so it can prefer a wrong
model. The AUC at the horizon is its proper counterpart.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(3)
n <- 300
d <- data.frame(x = rbinom(n, 1, 0.5))
t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))

cm <- compare_models(Event(time, status) ~ x, d, times = c(1, 2), folds = 3,
                     models = list(sx_model("fg"), sx_model("directcif", link = "PO"),
                                   sx_model("csc", baseline = "weibull"),
                                   "my model" = function(f, d) csc(f, d)))
cm
as.data.frame(cm)
report(cm, file = tempfile(fileext = ".html"))
}
\references{
\emph{Cross-validation:}
Stone M (1974). Cross-validatory choice and assessment of statistical predictions. Journal of the
  Royal Statistical Society, Series B 36:111-147.
Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed.
  Springer, Section 7.10.
Gerds TA, Schumacher M (2007). Efron-type measures of prediction error for survival analysis.
  Biometrics 63:1283-1287.
Hornung R (2020). Ordinal forests. Journal of Classification 37:4-17 (stratified folds).

\emph{Measures:} see \code{\link{brier_score}}.
Austin PC, Harrell FE, van Klaveren D (2020). Graphical calibration curves and the integrated
  calibration index (ICI) for survival models. Statistics in Medicine 39:2714-2742.
Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year
  predicted risks. Biostatistics 20:347-357.

All references: \code{sx_references("compare_models")}.
}
\seealso{
\code{\link{model_scan}}, \code{\link{report}}, \code{\link{brier_score}}, \code{\link{assess}},
\code{\link{decision_curve}}, \code{\link{directcif}}, \code{\link{fg}}, \code{\link{csc}},
\code{vignette("prediction", "SurvX")}.
}
