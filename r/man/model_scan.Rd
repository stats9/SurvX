\name{model_scan}
\alias{model_scan}
\alias{ModelScan}
\alias{report}
\title{Fit and compare all suitable models for a data set}
\usage{
model_scan(
  formula,
  data,
  cause = 1L,
  goal = c("prediction", "effect"),
  times = NULL,
  horizon = NULL,
  folds = 5L,
  seed = NULL,
  rng = c("R", "core"),
  depth = c("standard", "quick", "full"),
  models = NULL,
  verbose = FALSE,
  families = "auto",
  measures = "auto",
  cutoffs = NULL,
  se = c("estimated", "conservative")
)

report(x, file = NULL, ...)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, with at least one covariate or an \code{offset()}. Status
0/1 for one event type; 0, 1, ..., K for competing risks. Delayed entry is not supported.
With one event type the formula may contain \code{+ frailty(id)}: the candidates are then Cox
and parametric models with a shared gamma frailty (\code{\link{frailty}}) and, for comparison,
Cox and Weibull models (and a cure model) with the clusters ignored; the folds keep every
cluster whole and the predictions are for a subject from a new cluster (frailty integrated out).}

\item{data}{a data frame. Rows with missing values in the variables of \code{formula} are
removed.}

\item{cause}{competing risks: the cause whose cumulative incidence is predicted and compared.}

\item{goal}{\code{"prediction"} (default): the ranking is the answer. \code{"effect"}: in
addition, \code{summary()} and the report show the effect of every covariate in every model,
side by side, on the scale of each model (hazard ratio, subdistribution hazard ratio, odds
ratio, time ratio).}

\item{times}{times for the AUC and the calibration error. Default: the quartiles of the event
times of the cause.}

\item{horizon}{upper limit of the integrated Brier score, one time not before the first event. Default: the smaller of the 90th
percentiles of the event times of the cause and of all observed times.}

\item{folds}{number of cross-validation folds (at least 2).}

\item{seed}{seed of the fold assignment: a whole number, or \code{NULL} (default) to take the
seed from the random numbers of the session (so that \code{set.seed()} before the call governs
the result). With \code{rng = "R"} and a number the state of the session's generator is left as
it was; with \code{rng = "core"} a whole number is required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{depth}{how many models: \code{"quick"} (the basic models), \code{"standard"} (default), or
\code{"full"} (every form of model that can be ranked, see Details; many more models and a longer run). Flexible models
(generalized gamma, splines, GOR link) are tried only with at least 50 events of the cause.}

\item{models}{optional list of additional models, each \code{\link{sx_model}()} (which names itself) or a named function
\code{function(formula, data)} returning a fit with a \code{predict(fit, newdata, times, ...)}
method (the probability of the event or cumulative incidence of the cause, or for one event
type \code{type = "survival"}). They are added to the candidates of \code{families}. A model of the risk at chosen times
(\code{cifreg_binom()}, \code{pseudo_glm()}) must be fitted at the \code{times} of the scan, as \code{sx_model("cifreg_binom",
exposure = )} is; it is scored at these times only and gets no integrated score and no rank.}

\item{verbose}{print the name of every model while it is fitted.}

\item{families}{which models of the package are candidates. \code{"auto"} (default): those that suit the data, by
\code{depth}. Or one or several of \code{"cox"}, \code{"parsurv"}, \code{"cure"} (one event type), \code{"csc"},
\code{"fg"}, \code{"directcif"}, \code{"cif_coherent"} (competing risks), \code{"rforest"}, \code{"fg_path"} (both): the candidates of these
families only, at the variants of \code{depth}; \code{"cure"} named here is fitted also without a plateau. \code{"none"}:
only \code{models}. A family that does not suit the data is refused with the list of those that do.}

\item{measures}{the measures reported besides the integrated Brier score that ranks the models, as in
\code{\link{compare_models}}: \code{"auto"} (Brier score with IPA, AUC, calibration), or one or several of \code{"brier"},
\code{"ibs"}, \code{"auc"}, \code{"calibration"}, \code{"d"} (Royston-Sauerbrei \eqn{D} and \eqn{R^2_D}; one event type, no
clusters) and \code{"threshold"} (with \code{cutoffs}). The ranking is always by the integrated Brier score, a proper score
over the whole time range, so that the criterion cannot be chosen after the results are seen.}

\item{cutoffs, se}{as in \code{\link{compare_models}}: the risk cutoffs of \code{measures = "threshold"}, and whether the
standard errors at \code{times} include the estimation of the censoring distribution (\code{"estimated"}, default) or not
(\code{"conservative"}).}

\item{x}{a result of \code{model_scan()} (\code{report()} also takes results of \code{\link{assess}}, \code{\link{compare_models}},
\code{\link{model_guide}}, \code{\link{time_effects}}, \code{\link{adjusted_risk}},
\code{\link{separable_effects}} and \code{\link{sim_surv}}; for the last see \code{\link{sim_describe}}).}

\item{file}{(\code{report()}) the HTML file to write, for example \code{"report.html"}; an existing file of this name is replaced.
\code{NULL} (default): the report is written to a temporary file, which an interactive session shows at once in the viewer or the browser
and which is deleted when R ends. Nothing is ever written to the working directory unless it is named here.}

\item{...}{\code{report()}: \code{width} and \code{height} of the figures in inches, at most 200 (default 7 x 5; 8 x 4.5 for \code{\link{compare_models}} and
\code{\link{adjusted_risk}}, 9 x 4.5 for \code{\link{separable_effects}}).}
}
\value{
An S7 object of class \code{ModelScan}. \code{x@table} (also \code{as.data.frame(x)}) has one
row per model: \code{model}, \code{family}, \code{likelihood} (\code{"full"}, \code{"partial"},
\code{"pseudo"}), \code{fitted}, \code{converged}, \code{loglik}, \code{npar}, \code{aic},
\code{delta_aic}, \code{ibs_cv}, \code{ipa_cv}, \code{auc_cv} (mean over \code{times}), \code{iauc_cv}
(time-averaged AUC over the grid: trapezoidal integral over the grid points where the AUC is
defined, divided by their range), \code{calib_cv}, \code{ici_cv} (mean ICI over \code{times}),
\code{np_distance}, \code{folds_failed}, \code{checks}, \code{rank}, \code{diff_best},
\code{se_diff}, \code{equivalent}. Also \code{x@per_time} (measures at each of \code{times},
with the standard errors, paired differences, O/E and ICI of \code{\link{compare_models}}, cross-validated; with
\code{measures = "d"} also \code{d_cv}, \code{r2_d_cv} and their limits), \code{x@threshold} (\code{measures = "threshold"}),
\code{x@measures},
\code{x@brier} (cross-validated Brier score on the grid), \code{x@effects} (with
\code{goal = "effect"}) and \code{x@fits} (the models fitted to the full data, for further use).
\code{x@seed} and \code{x@rng} record the seed and the generator (\code{"R"} or \code{"core"}).

Methods:
\tabular{ll}{
  \code{print(x)} \tab the ten best models, the reading, the models not fitted with the reason, and the meaning of the columns; with \code{goal = "effect"} the effects of the covariates \cr
  \code{summary(x)} \tab the same for all models, with the threshold table when it was asked for \cr
  \code{plot(x, which)} \tab \code{"ranking"} (IBS with the standard error of the difference from the best model; filled circles: the models
    of rank 1, open circles: the others), \code{"fit"} (average prediction
    against the non-parametric estimate), \code{"brier"} (prediction error over time),
    \code{"calibration"}; \code{top} models in the last three; \code{legend}, \code{reference} (dotted and diagonal reference
    lines) and \code{interval} (the standard-error bars) switch layers off; \code{col}, \code{lwd}; \code{title}, \code{subtitle},
    \code{xlab}, \code{ylab}, \code{caption} are the package text when not given, a string to replace it, \code{NULL} to remove it \cr
  \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file}: tables, figures, methods, references (for \code{\link{assess}},
    \code{\link{compare_models}} and \code{\link{model_guide}} also the settings and the call) \cr
  \code{as.data.frame(x, what)} \tab \code{"table"} (default), \code{"per_time"} or \code{"threshold"} \cr
  \code{\link{sx_references}(x)} \tab the references of the methods \cr
}
}
\description{
Fits every model of the package that suits the data (one event type or competing risks) and
compares them on criteria that are valid for the comparison at hand: cross-validated prediction
for all models, the likelihood only within the models that share one, and checks of the
assumptions of every model. The result is a ranking with the models that predict equally well
grouped together, a reading in plain words, figures and, with \code{report()}, a complete HTML
report with the methods and references.

\strong{Use it when} you want an overview of how the models of the package fit your data before
choosing one, or want to show that the conclusion does not depend on the model.

\strong{Use something else when} the models and times are already chosen (\code{\link{compare_models}}), given predictions
are evaluated without refitting (\code{\link{assess}}), help is wanted in choosing which model suits the question
(\code{\link{model_guide}}), or the data have delayed entry.

\strong{It does not choose for you.} Models whose prediction error differs by less than its
standard error are equally good for prediction; choose among them on the question (rates or
risks), the assumptions and simplicity. Confidence intervals of a model chosen from the table
do not account for the choice.
}
\details{
\subsection{The models}{
\describe{
  \item{One event type}{\code{\link{cox}}; \code{\link{parsurv}} with the exponential, Weibull,
    Gompertz (PH), log-normal and log-logistic (AFT) distributions, with \code{depth = "standard"}
    also the generalized gamma and the Royston-Parmar spline, with \code{"full"} the piecewise
    exponential; \code{\link{cure}} models (mixture) when the Kaplan-Meier curve levels off, with the Weibull and
    log-normal distributions (\code{"quick"}: Weibull). The screening rule for a plateau: the curve is flat over at
    least the last fifth of follow-up, with at least 10\% of the subjects event-free and at least
    10 subjects censored after the last event. It is not a test; look at \code{plot(km(...))}.}
  \item{Competing risks}{cause-specific Cox and parametric (Weibull, log-normal, spline) models
    (\code{\link{csc}}); \code{\link{fg}}; direct models (\code{\link{directcif}}): joint and weighted Gompertz
    with PH and PO links, the constrained model with a Gompertz baseline, and with \code{"standard"} the weighted
    GOR link and Weibull mixture and the time ratios of the competing causes (\code{timing}).}
  \item{\code{depth = "full"}}{every form of model of the package that can be ranked: \code{cure} models, mixture and
    non-mixture, with every distribution of \code{\link{parsurv}}; cause-specific models with every one of these
    distributions; direct models with every baseline, the PH, PO and GOR links, joint and weighted, the constrained
    model with every baseline that has a plateau (PH link, Weibull \eqn{G}) and with every \eqn{G} (Gompertz); the Fine-Gray models of all
    causes made coherent (\code{\link{cif_coherent}}); \code{\link{rforest}} with every split method; \code{\link{fg_path}}
    with every penalty. The exponential and Weibull distributions on the AFT scale are not repeated, being the same
    models as on the PH scale. Numerical settings (number of trees, degrees of freedom, cut points, \eqn{\alpha} of the
    elastic net) stay at their defaults; other values are given in \code{models}. Models that do not converge or cannot
    be fitted are listed as not fitted. With fewer than 50 events of the cause the distributions, links and baselines
    beyond those of \code{"standard"} are not tried.}
}
}
\subsection{The criteria}{
Three kinds of evidence are kept apart:
\enumerate{
  \item \strong{Prediction, for every model.} Every model is fitted in K-fold cross-validation and
    predicts the probability of the event (or cumulative incidence of the cause) of the left-out
    subjects. On the pooled out-of-fold predictions: the integrated Brier score (IBS) over
    \code{(0, horizon]} with inverse probability of censoring weights, the index of prediction
    accuracy (IPA, 1 minus the ratio to the model without covariates), the time-dependent AUC and
    the calibration error at \code{times}. These measures compare any models, whatever their
    likelihood.
  \item \strong{Likelihood, within comparable models only.} AIC is reported for the models with a
    full likelihood of the same data: the parametric and cure models for one event type; the
    parametric cause-specific, joint and constrained direct models for competing risks (their
    likelihoods are all the joint density of the time and the cause). The Cox and cause-specific
    Cox models have a partial likelihood, Fine-Gray and weighted direct models a weighted
    pseudo-likelihood: no AIC.
  \item \strong{Checks.} Convergence; the test of proportional hazards (\code{\link{ph_test}}) for the
    Cox and cause-specific Cox models and of proportional subdistribution hazards for the Fine-Gray models. The other models with
    covariate effects that are constant over time (parametric, cure, frailty, direct and penalised models) have no such test here, and the table says so.
    For joint direct models, subjects whose predicted incidences add up to more than
    one; and for every model the largest distance between its average predicted risk and the
    non-parametric estimate (Kaplan-Meier or Aalen-Johansen) on the evaluation grid.
}
}
\subsection{Ranking}{
The models are ranked on the cross-validated IBS. The standard error of the difference from the
best model is the standard deviation of the fold-wise differences in IBS divided by the square
root of the number of folds (a paired comparison: the same folds for every model). Every model
within one standard error of the best gets rank 1: the one-standard-error rule of Hastie,
Tibshirani and Friedman (2009, Section 7.10). The other models are numbered after them in the
order of their IBS (\code{as.data.frame(x)}, columns \code{rank} and \code{equivalent}). The printed table is
in the order of the IBS and marks the models of rank 1 in the column \code{near best}. The reading also says when no model predicts clearly better than the model
without covariates (largest IPA below 0.01), and when AIC clearly disfavours (dAIC > 10) a model
of rank 1.
}
}
\section{Interpreting the result}{

\describe{
  \item{\code{IBS}, \code{from best (SE)}, \code{near best}}{prediction error, lower is better; its difference from the
    best model with the standard error of that difference; and \code{yes} where the difference is at most one standard
    error. Such a difference is not evidence that one model predicts better; with a large standard error it is not
    evidence of equality either.}
  \item{\code{IPA \%}}{share of the prediction error of the model without covariates that the model
    removes, in percent; 0 = no better than no covariates, negative = worse.}
  \item{\code{AUC}}{discrimination at \code{times} (averaged): the probability that a subject who
    has the event by \eqn{t} has a higher predicted risk than one who does not.}
  \item{\code{calib}}{calibration error at \code{times} (averaged): mean absolute difference
    between predicted and observed risk in ten risk groups. Small is good.}
  \item{\code{dAIC}}{difference from the smallest AIC among the comparable models. Differences
    below 2 are small, above 10 large (Burnham and Anderson 2002, Section 2.6).}
  \item{\code{checks}}{"ok" (every check that applies was made and found nothing), or the problems found. A model with a problem can still predict well;
    it should not be used to interpret effects without addressing the problem. "PH doubtful": the global test of proportional
    (subdistribution) hazards has p < 0.05. "constant effects not tested": an assumption that was not examined, neither a
    problem nor a confirmation. "assumptions not checked": a model of another package.}
  \item{Rates or risks}{with competing risks, the cause-specific models describe the rate of the
    event among those still event-free; Fine-Gray and the direct models describe the cumulative
    incidence. They answer different questions, and a covariate can have different effects on
    the two (Putter, Fiocco and Geskus 2007; Latouche et al. 2013). \code{goal = "effect"} shows
    both side by side.}
}
A sentence for a report: \emph{"We compared twelve candidate models in 5-fold cross-validation.
Four models, the cause-specific Cox model, the Fine-Gray model and two direct parametric models,
had integrated Brier scores within one standard error of the best (0.112); we report the
Fine-Gray model, whose subdistribution hazard ratios refer to the cumulative incidence."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring}{as for every measure that uses censoring weights; the Kaplan-Meier
    estimate of the censoring distribution has no covariates.}
  \item{Enough events}{with fewer than about 10 events per fold and cause, the fold-wise measures
    are unstable and many flexible models fail; use \code{folds = 3} or \code{depth = "quick"}.}
  \item{The candidate set}{the ranking only compares the models that were fitted. Models that
    failed are listed under "Not fitted".}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{Not fitted: ...}}{the model failed on the full data or did not give finite
    predictions; with \code{verbose = TRUE} the models are named as they are fitted.}
  \item{\code{IBS} is \code{-}}{the model failed in at least one fold (\code{folds_failed} in
    \code{as.data.frame(x)}).}
  \item{\code{no model could be compared. ...}}{every candidate was left out; the message gives the reason for each.}
  \item{\code{families: "..." does not apply to ...}}{for example \code{"fg"} with one event type.}
  \item{\code{predict() of this model gives values outside [0, 1] ...}}{a model of \code{models} returns something else than
    a probability, for example a linear predictor; it is listed as not fitted.}
  \item{\code{UNRELIABLE VALUES at time ...}, \code{horizon = ... is beyond ...}}{a time after the last observed time cannot be evaluated;
    the reading then says NOT RELIABLE in place of naming a best model. Give times within the follow-up.}
  \item{\code{fewer clusters than folds}, \code{fewer subjects than folds}}{give fewer \code{folds}.}
  \item{Long computing times}{every model is fitted \code{folds + 1} times; the weighted GOR and
    spline models are the slowest. Use \code{depth = "quick"} first.}
}
}

\section{Works with}{

The additional \code{models} come from \code{\link{sx_model}} or a function. Not candidates: \code{\link{landmark}} models
(they predict from a landmark time), \code{\link{cifreg_binom}} and \code{\link{pseudo_glm}} (chosen times only; give them in \code{models}),
curves by group (\code{\link{km}}, \code{\link{aj}}) and models of treatment effects (\code{\link{causal_forest}}). The result has \code{print()},
\code{summary()}, \code{plot()}, \code{ggplot2::autoplot()} (one figure per call, chosen by \code{which}),
\code{as.data.frame()}, \code{report()} and \code{\link{sx_references}}. It is a comparison, not a model: \code{coef()} and
\code{predict()} are not defined, and \code{\link{assess}} and \code{\link{compare_models}} refuse it; take the fitted
models from the slot \code{fits} (for example \code{x@fits[["Cox"]]}).
}

\section{Validation}{

\code{model_scan()} calls the functions of the package, which are validated against reference
implementations (see their help pages and \code{vignette("validation", package = "SurvX")}),
and the measures of \code{\link{brier_score}}, \code{\link{auc_t}} and \code{\link{calibration}}.
The fold assignment, ranking and standard errors are tested in the test suite of the package.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
## one event type
set.seed(1)
n <- 300
d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n))
t <- rweibull(n, 1.4, exp(1 - 0.5 * d$x + 0.3 * d$z)); cens <- runif(n, 0, 5)
d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
sc <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3)
sc
plot(sc, which = "ranking")

\donttest{
## competing risks, with the effects of the covariates in every model
set.seed(2)
n <- 400
g <- factor(sample(c("A", "B", "C"), n, TRUE))
t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8)
d2 <- data.frame(g, time = pmin(t1, t2, cens))
d2$status <- ifelse(d2$time == cens, 0, ifelse(t1 < t2, 1, 2))
sc2 <- model_scan(Event(time, status) ~ g, d2, cause = 1,
                  goal = "effect", depth = "quick", folds = 3)
summary(sc2)
plot(sc2)
report(sc2, file = tempfile(fileext = ".html"))
}
}
\references{
\emph{Prediction error and its estimation under censoring}

Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic
classification schemes for survival data. Stat Med 18:2529-2545.

Gerds TA, Schumacher M (2006) Consistent estimation of the expected Brier score in general
survival models with right-censored event times. Biom J 48:1029-1040.

Kattan MW, Gerds TA (2018) The index of prediction accuracy: an intuitive measure useful for
evaluating risk prediction models. Diagn Progn Res 2:7.

\emph{Discrimination and calibration}

Blanche P, Dartigues JF, Jacqmin-Gadda H (2013) Estimating and comparing time-dependent areas
under receiver operating characteristic curves for censored event times with competing risks.
Stat Med 32:5381-5397.

Gerds TA, Andersen PK, Kattan MW (2014) Calibration plots for risk prediction models in the
presence of competing risks. Stat Med 33:3191-3203.

\emph{Cross-validation and model choice}

Hastie T, Tibshirani R, Friedman J (2009) The Elements of Statistical Learning, 2nd ed.
Springer, Section 7.10.

Akaike H (1974) A new look at the statistical model identification. IEEE Trans Automat Contr
19:716-723.

Burnham KP, Anderson DR (2002) Model Selection and Multimodel Inference: A Practical
Information-Theoretic Approach, 2nd ed. Springer.

\emph{Rates and risks with competing risks}

Putter H, Fiocco M, Geskus RB (2007) Tutorial in biostatistics: competing risks and multi-state
models. Stat Med 26:2389-2430.

Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013) A competing risks analysis should
report results on all cause-specific hazards and cumulative incidence functions. J Clin
Epidemiol 66:648-653.

All references: \code{sx_references("model_scan")}.
}
\seealso{
\code{\link{compare_models}} (a chosen set of models at chosen times),
\code{\link{brier_score}}, \code{\link{ph_test}}, \code{\link{time_effects}}, \code{\link{km}},
\code{\link{aj}}, \code{vignette("prediction", "SurvX")}.
}
