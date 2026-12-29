#' Adjusted absolute risks and causal contrasts between treatments
#'
#' @description
#' Estimates, for each value of a treatment (or exposure), the absolute risk of the event, or the
#' cumulative incidence of a cause, that would have been seen had everyone in the data received that
#' value, and the differences and ratios between treatments, at chosen times and as curves over
#' follow-up. Three methods are available and can be compared: standardisation of a fitted outcome
#' model (the g-formula), inverse probability of treatment weighting, and the augmented estimator
#' (AIPTW) that combines both and stays valid if one of the two models is wrong. Intervals come from
#' a bootstrap in which the models are refitted, or, for the two weighting methods and for \code{\link{cifreg_binom}} models, from the influence function.
#' The population can be all subjects, the treated, the controls, or the subjects for whom the choice of treatment was
#' open (overlap and matching weights), which remains stable where some subjects could hardly receive one of the treatments.
#'
#' \strong{Use it when} the question is "how much would the risk change if everyone were treated
#' rather than not", in an observational study or to turn the hazard ratios of a trial into absolute
#' risks adjusted for covariates. Hazard ratios do not answer that question; absolute risks do.
#'
#' \strong{Use something else when} you want the risk of a particular patient (\code{predict()} of
#' the model) or a summary that needs no model (\code{\link{km}}, \code{\link{aj}} by group).
#' @param fit the outcome model: a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
#'   \code{\link{directcif}}, \code{\link{cifreg_binom}}, \code{\link{parsurv}}, \code{\link{cure}} or the result of
#'   \code{\link{time_effects}}. It must contain the treatment as a covariate (or, for \code{cox} and
#'   \code{csc}, as a stratum) and should contain the confounders. It must have been fitted with
#'   \code{data = }, so that it can be refitted in bootstrap samples. A \code{cox()} or \code{parsurv()}
#'   model with \code{+ frailty(id)} is standardised with the frailty integrated out (the marginal
#'   risk of a subject from a new cluster, \code{predict(fit, frailty = "marginal")}); in the bootstrap
#'   the clusters are resampled whole, and a cluster drawn twice enters the refit as two clusters.
#' @param data the data frame the model was fitted to.
#' @param treatment the name of the treatment variable (a column of \code{data}): a factor, character,
#'   logical or 0/1 variable with at most 10 values.
#' @param times times at which risks and contrasts are reported. Default: the quartiles of the event
#'   times of the cause (two significant digits). Curves are computed on a grid over follow-up in
#'   addition. A \code{\link{cifreg_binom}} model gives the risks at the times of its fit only: by default all of them, and
#'   there is no curve between them.
#' @param cause competing risks: the cause whose cumulative incidence is compared (for \code{fg} the
#'   cause of the model).
#' @param method \code{"gformula"} (default): standardisation of the outcome model.
#'   \code{"ipw"}: inverse probability of treatment weighting with a model for the treatment.
#'   \code{"both"}: both, side by side. \code{"aiptw"}: the augmented estimator (outcome model, treatment
#'   model and a model of the censoring time; \code{cox}, \code{csc}, \code{parsurv} and parametric
#'   competing-risks outcome models). \code{"all"}: the three, side by side.
#' @param ps_formula the model of the treatment for \code{"ipw"}: \code{treatment ~ covariates}.
#'   Default: the treatment on all other terms of the outcome model (main effects); for a \code{cure()}
#'   model, the terms of the latency formula and of the formula of the cured fraction.
#' @param trim truncation of the weights at the \code{trim} and \code{1 - trim} quantiles (for example
#'   0.01) when some weights are extreme; 0 (default) for none. Without a treatment model (\code{method = "gformula"}) \code{trim} and
#'   \code{ps_formula} have no effect.
#'   Only for \code{estimand = "ATE"}, \code{"ATT"} and \code{"ATC"}: overlap and matching weights have no extreme values.
#' @param B number of bootstrap samples; 0: no bootstrap, with intervals from the influence function for the weighting
#'   methods and none for the g-formula.
#' @param seed seed of the bootstrap: a whole number, or \code{NULL} (default) to take the seed
#'   from the random numbers of the session (so that \code{set.seed()} before the call governs the
#'   result). With \code{rng = "R"} and a number the state of the session's generator is left as it
#'   was; with \code{rng = "core"} a whole number is required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @param level confidence level.
#' @param reference the treatment value against which the others are compared; default the first
#'   level.
#' @param censoring \code{method = "aiptw"} only: the model of the censoring time, a one-sided formula such
#'   as \code{~ age + sex} fitted by a Cox model (default: the covariates of the outcome model, treatment
#'   included; for a \code{cure()} model, those of both of its formulas), or \code{~ 1} for the Kaplan-Meier estimator of the censoring distribution.
#' @param augment \code{method = "aiptw"} only: \code{TRUE} (default) adds the augmentation by the censoring
#'   martingale (the efficient estimator); \code{FALSE} uses the censoring weights only (and is the only choice
#'   for an outcome model fitted by \code{fg()} or \code{directcif()}).
#' @param threads outcome model a parametric \code{csc()} fit: number of threads of its predictions, which integrate the
#'   hazards numerically for every subject and take almost all the time of the bootstrap. Default 2; the results do not
#'   depend on it. On a computer with more processors give more, for example \code{threads = 8}
#'   (\code{parallel::detectCores()} shows how many logical processors there are). With another outcome model the
#'   argument has no effect and a warning says so.
#' @param estimand the target population, the subjects whose risks are compared: \code{"ATE"} (default) all subjects;
#'   \code{"ATT"} the subjects who received the treatment \code{focal}; \code{"ATC"} those with the \code{reference} value;
#'   \code{"overlap"} the subjects who could have received any of the treatments, weighted by how open the choice was
#'   (overlap weights); \code{"matching"} the subjects whom one-to-one matching on the propensity score would keep
#'   (matching weights). Every \code{method} takes every \code{estimand}.
#' @param focal \code{estimand = "ATT"} only: the treatment value whose subjects are the target population. Default with two
#'   values: the one that is not the reference; required with more.
#' @details
#' \subsection{Standardisation (g-formula)}{
#' For each treatment value \eqn{a}, the outcome model predicts the risk \eqn{F(t \mid a, z_i)} of
#' every subject with the treatment set to \eqn{a} and the other covariates \eqn{z_i} as observed, and
#' the predictions are averaged: \eqn{\hat F_a(t) = n^{-1} \sum_i \hat F(t \mid a, z_i)}
#' (Robins 1986; Hernan and Robins 2020, Chapter 13). For one event type the risk is one minus the
#' predicted survival; for competing risks the predicted cumulative incidence of the cause. The model
#' can contain interactions of the treatment with covariates and, through \code{\link{time_effects}},
#' time-varying effects.
#' }
#' \subsection{Inverse probability of treatment weighting}{
#' A logistic (two values) or multinomial logistic (more values) model gives the probability
#' \eqn{e_a(z)} of each treatment; subjects get the stabilised weight \eqn{P(A = a)/e_A(z)}, and the
#' weighted Kaplan-Meier (one event type) or Aalen-Johansen estimate (competing risks) is computed in
#' each treatment group (Cole and Hernan 2004; Neumann and Billionnet 2016). Delayed entry of the
#' outcome model is used. Balance is shown by standardised mean differences of the covariates before
#' and after weighting, and the weights by the effective sample size and the largest weight (Austin
#' and Stuart 2015).
#' }
#' \subsection{Augmented inverse probability of treatment weighting (AIPTW)}{
#' The estimate for treatment value \eqn{a} is
#' \eqn{n^{-1}\sum_i [\,\hat F(t \mid a, z_i) + 1\{A_i = a\}\,\hat e_i^{-1}\{\hat\varphi_i - \hat F(t \mid a, z_i)\}\,]}, where
#' \eqn{\hat\varphi_i = 1\{T_i \le t, \text{cause}\}/\hat G(T_i-)} is the censoring-weighted outcome and, with
#' \code{augment = TRUE}, \eqn{\hat\varphi_i} also contains
#' \eqn{\int_0^{t \wedge T_i} \{\hat F(t) - \hat F(u)\}/\{\hat S(u)\hat G(u-)\}\,d\hat M^C_i(u)}, the integral against the
#' censoring martingale (Bang and Robins 2005; Tsiatis 2006; Bai et al. 2013; Ozenne et al. 2020). The
#' estimate is consistent if the treatment model and the censoring model are right, or if the outcome
#' model is right, and it is efficient if all are. Without bootstrap (\code{B = 0}) the standard errors
#' are those of the influence function with the models treated as known; they are valid when the
#' models are right and a little conservative (\code{riskRegression::ate} reports the smaller
#' standard error that accounts for the estimation of the models, \code{known.nuisance = FALSE});
#' \code{B > 0} gives bootstrap intervals that account for it.
#'
#' The outcome models of AIPTW are those of \code{cox()}, \code{csc()}, \code{parsurv()}, \code{cure()} and the
#' parametric competing-risks models. \code{fg()} and \code{directcif()} give the cumulative incidence of one
#' cause only, not the all-cause survival that the augmentation needs: they are accepted with
#' \code{augment = FALSE} (outcome model, treatment weights and censoring weights, without the augmentation) and
#' refused otherwise, with the advice to use \code{csc()}. The nuisance functions are held on a grid of the evaluation
#' times, the censoring times and the observed time just before each of them (exact, because the censoring
#' survival jumps only at censoring times); when the memory needed exceeds
#' \code{getOption("survx.aiptw_max_cells", 1.5e8)} values the call stops and names \code{augment = FALSE}, which needs
#' no survival matrices. Delayed entry is not available with AIPTW: no augmented estimator for left-truncated
#' data is derived in the literature cited here; \code{method = "gformula"} and \code{"ipw"} use the entry of the outcome model.
#' }
#' \subsection{Target population (estimand)}{
#' The weights of the subjects are \eqn{h(z)/e_A(z)}, and the estimates refer to the population in which a subject with
#' covariates \eqn{z} counts \eqn{h(z)} times (Li, Morgan and Zaslavsky 2018; Li and Li 2019, for more than two treatments):
#' \tabular{lll}{
#'   \code{estimand} \tab \eqn{h(z)} \tab weight with two values \cr
#'   \code{"ATE"} \tab 1 \tab \eqn{1/e} and \eqn{1/(1-e)}, stabilised \cr
#'   \code{"ATT"}, \code{"ATC"} \tab \eqn{e_f(z)} \tab 1 in the group \eqn{f}, \eqn{e_f/e_A} in the others \cr
#'   \code{"overlap"} \tab \eqn{\{\sum_k 1/e_k(z)\}^{-1}} \tab the probability of the other treatment \cr
#'   \code{"matching"} \tab \eqn{\min_k e_k(z)} \tab \eqn{\min(e, 1-e)/e_A} \cr
#' }
#' With two treatments, overlap weights from the logistic model balance the means of its covariates exactly and give the smallest variance
#' among all \eqn{h} when the outcome varies equally in both groups (Li, Morgan and Zaslavsky 2018); matching weights are the weighting analogue of
#' one-to-one matching (Li and Greene 2013; Yoshida et al. 2017, for more treatments). For survival curves see Cheng et al. (2022).
#' The g-formula averages the predictions over the same population: over the subjects of the group, or with the weights
#' \eqn{h(z_i)}, for which the treatment model is fitted too. The augmented estimator corrects that average by the weighted
#' residuals (Mao, Li and Greene 2019; Zeng et al. 2023; for a treatment group Chernozhukov et al. 2018). It is consistent for \code{"ATT"} and
#' \code{"ATC"} if the outcome model or the treatment model is right (with the censoring model). For \code{"overlap"} and \code{"matching"} the treatment model
#' defines the population and must be right; the outcome model then only makes the estimate more precise.
#'
#' \code{weights(x)} gives the weights for other models, for example \code{cox(..., weights = weights(x))} with
#' \code{cluster(id)} for robust standard errors: a marginal hazard ratio in the same population. SurvX does not match
#' subjects. After matching with another package its weights and matched sets go into the model in the same way (see the examples; Ho et al. 2011).
#' }
#' \subsection{Standard errors without bootstrap}{
#' With \code{B = 0} the standard errors of \code{"ipw"} are those of the influence function of the weighted Kaplan-Meier or
#' Aalen-Johansen estimate, with the estimation of the treatment model, clusters, delayed entry and case weights taken into account: the exact
#' infinitesimal jackknife. Without censoring they are the sandwich standard errors of Li, Morgan and Zaslavsky (2018) and Mao, Li and Greene (2019);
#' for censored data with competing risks or entry, and with truncated weights (\code{trim}), they are an extension of them, validated by numerical derivatives, the bootstrap
#' and simulation. For \code{"aiptw"} the models are treated as known with \code{estimand = "ATE"}; otherwise the estimation of the treatment
#' model is included and the outcome and censoring models are treated as known. These standard errors need a right treatment
#' model: use \code{B > 0} in doubt. For the g-formula of a \code{\link{cifreg_binom}} model
#' (all subjects, the treated or the controls) they come from the influence function of the standardised risk, with the estimation of the coefficients and
#' of the censoring weights (Scheike et al. 2008; Ozenne et al. 2020); for the joint model of all causes (\code{exposure}) this is an extension by the same formula,
#' validated by the numerical infinitesimal jackknife. The g-formula of the other models has intervals only from the bootstrap.
#' }
#' \subsection{Case weights}{
#' The case weights of the outcome model (\code{weights} of \code{cox()}, \code{fg()} or \code{parsurv()}) weight every estimate: the
#' standardisation average, the treatment model and the stabilised weights, the weighted Kaplan-Meier or
#' Aalen-Johansen estimate of the IPW, the censoring model, and the AIPTW estimate with its standard error are those
#' of the data in which each subject is repeated as many times as its weight (whole-number weights give identical
#' numbers; checked against repeated rows and by a Monte Carlo with informative sampling). The
#' standard errors without bootstrap are those of frequency weights, not a survey-design variance: use \code{B > 0} for
#' sampling weights. With \code{trim > 0} the quantiles are those of the stabilised weights of the subjects.
#' }
#' \subsection{Contrasts and intervals}{
#' Risk differences \eqn{\hat F_a(t) - \hat F_{ref}(t)} and ratios \eqn{\hat F_a(t)/\hat F_{ref}(t)}.
#' With \code{B > 0} the subjects (clusters, if the model has them) are resampled, the outcome model is
#' refitted with its own call (and the treatment model refitted), and percentile intervals are
#' reported; the p-value of a difference uses the bootstrap standard error. Samples in which a
#' treatment value is missing or a model fails are skipped and counted.
#' }
#' @section Interpreting the result:
#' \describe{
#'   \item{Risk by treatment}{the risk that would have been observed by time \eqn{t} had everyone
#'     received that treatment, in a population with the covariate distribution of the data.}
#'   \item{Target population}{with another \code{estimand} the risks are those of that population, not of all subjects. The
#'     effect in the treated answers "what did the treatment do to those who received it", the effect in the controls "what would it do to those who
#'     did not", and overlap weights "what does it do where the choice is open". They differ when the effect depends on the covariates.}
#'   \item{Risk difference}{in percentage points: the change in absolute risk from treating everyone
#'     with one value rather than the reference. Its inverse is a number needed to treat.}
#'   \item{Competing risks}{the contrast is a total effect on the cumulative incidence, which includes
#'     the effect of treatment on the competing causes: a treatment that prevents the competing event
#'     can increase the incidence of the cause of interest.}
#'   \item{\code{method = "both"}}{the two methods rest on different models, the outcome model and the
#'     treatment model. Close agreement is reassuring; a large difference means that at least one model
#'     is wrong.}
#' }
#' A sentence for a report: \emph{"Standardised to the covariate distribution of the cohort, the
#' 5-year risk of death was 18.2\% had all patients been treated and 24.9\% had none been treated, a
#' difference of -6.7 percentage points (95\% bootstrap CI -10.9 to -2.5)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{No unmeasured confounding}{every common cause of treatment and outcome is among the
#'     covariates. This cannot be checked from the data.}
#'   \item{Positivity}{every subject could have received every treatment: look at the range of the
#'     propensity scores, \code{plot(x, which = "propensity")} and the largest weights (\code{method = "ipw"} or \code{"both"}). The
#'     effect in one group needs only that its subjects could have received the other treatments; overlap and matching weights
#'     turn to the subjects who could have received every treatment.}
#'   \item{Correct models}{the outcome model for the g-formula (check it with \code{\link{ph_test}},
#'     \code{\link{time_effects}} and \code{\link{model_scan}}), the treatment model for IPW
#'     (balance after weighting: \code{plot(x, which = "balance")}).}
#'   \item{Baseline covariates}{one row per subject; the g-formula with covariates that change over
#'     follow-up needs methods not provided here.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{data does not match the model}}{give the same data frame that the model was fitted
#'     to; rows with missing values in the variables of the model are dropped as in the fit.}
#'   \item{\code{the model call has no 'data' argument}}{fit the model with \code{data = } so that it
#'     can be refitted in bootstrap samples, or use \code{B = 0}.}
#'   \item{\code{the incidences of the causes together passed 1 for some subjects at late times of the plotted curve}}{the curve is computed on a grid up to the last event of the cause, and where very few subjects are at risk the predicted incidences of all causes can add up to more than 1 and are limited to 1. The warning is given once and states whether the requested \code{times} are touched (then those estimates are not reliable) or only the end of the curve; use earlier \code{times} or a model with fewer extreme covariate values.}
#'   \item{\code{the covariates ... separate the treatment values completely}}{the treatment model gives every subject probability 1 of the
#'     treatment received: no weights can balance the groups. Leave out the covariate that determines the treatment; if it is a
#'     confounder, the effect cannot be estimated from these data.}
#'   \item{\code{some propensity scores are near 0 or 1}}{a few subjects carry very large weights. \code{trim = 0.01} truncates them, which
#'     introduces some bias; \code{estimand = "overlap"} avoids them by changing the population, which must then be named in the report.}
#'   \item{\code{the cifreg_binom() model did not converge}}{its coefficients do not solve the estimating equation, often because few subjects are still at
#'   risk at the last time: choose an earlier time, fewer covariates or modifiers, or fewer levels of the exposure.}
#'   \item{\code{the cifreg_binom() model was fitted for the cumulative incidence at time}}{this model says nothing about other times: leave
#'     \code{times} out, or fit the model at the times that are needed (with \code{exposure} at several).}
#'   \item{\code{needs focal}}{with more than two treatment values name the treated group, for example \code{focal = "B"}.}
#'   \item{Long computing times}{the model is refitted \code{B} times; check with \code{B = 0} first.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame}, \code{plot} (\code{col}, \code{lty}, \code{lwd}, \code{interval}, \code{reference}, \code{legend}, \code{which} and the texts), \code{weights}, \code{report} (an HTML
#'     report with the tables, figures, methods and references), \code{\link{sx_references}(x)}.}
#'   \item{Input}{the outcome model is a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}}, \code{\link{cifreg_binom}} (not with
#'     \code{method = "aiptw"}; the figure shows points with intervals at the times of the fit),
#'     \code{\link{parsurv}}, \code{\link{cure}} (also with \code{frailty()}) or the refitted model of \code{\link{time_effects}}.}
#'   \item{Output used by}{\code{\link{cox}}, \code{\link{fg}} and \code{\link{parsurv}} through \code{weights = weights(x)}; rows that the model did not use have a missing weight and are left out there.}
#'   \item{Refused, with a message}{\code{coef}, \code{vcov}, \code{predict}, \code{residuals} and the prediction measures
#'     (\code{\link{assess}}): the result is a population-average risk under each treatment, not a model or a prediction for
#'     each subject; evaluate the outcome model itself.}
#' }
#' @section Validation:
#' With a binary treatment and no other covariates both methods reduce to the Kaplan-Meier or
#' Aalen-Johansen estimate in each group, which is checked in the test suite, as are the weighted
#' estimator against the weighted estimates of \pkg{survival} and the multinomial model against
#' \code{stats::glm} for two values. AIPTW equals the estimator written out in plain R, and
#' \code{riskRegression::ate(estimator = "AIPTW")} to 3e-13 (one event type) and to 1.5e-11 for
#' competing risks once its censoring survival and its standard error convention are given to the
#' core (\code{validation/aiptw/}). For \code{\link{cifreg_binom}} the g-formula and its standard errors equal those of \code{mets::binregG} to 3e-15 and, for every link, the
#' joint model and clusters, the numerical infinitesimal jackknife to 4e-11 (\code{validation/binjoint/standardise.R}).
#'
#' For the five values of \code{estimand} and without censoring, estimates and standard errors with two treatments equal those of \pkg{PSweight} to 1.5e-12 and
#' 4e-11 in absolute value; with three they differ by up to 6e-5, because its multinomial model stops before convergence (the score of
#' the fit is 3e-4 there and 1e-14 here). The weights equal those of \pkg{WeightIt} (relative difference 9e-8), weighted Kaplan-Meier
#' estimates those of \pkg{survival} (2e-15) and \pkg{PSsurvival} (2e-6). The standard error of \code{PSsurvival::weightedKM} is that of Greenwood's formula with
#' the weights as numbers of subjects and is up to 2.5 times too large or too small; the one given here agrees with the bootstrap. In a simulation of 320 data
#' sets of 600 subjects with competing risks the 95\% intervals of the risk difference covered the true value in 92\% to 98\% of the
#' data sets with a right treatment model, and in 87\% for the effect in the treated with a wrong one
#' (\code{validation/aiptw/}).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{AdjustedRisk} with \code{x@risk} (method, level, time, risk, se, lower,
#' upper), \code{x@contrast} (method, level, reference, time, difference, se, lower, upper, ratio,
#' ratio_lower, ratio_upper, p), \code{x@curve} (the risks on a grid over follow-up) and \code{x@ps}
#' (propensity score ranges, weights and balance of the treatment model), \code{x@estimand} and \code{x@focal}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(x)} \tab risks, contrasts and a reading \cr
#'   \code{summary(x)} \tab also the balance of every covariate \cr
#'   \code{plot(x, which = "propensity")} \tab mirrored histograms of the propensity scores before (lines) and after weighting (filled); one panel per treatment value when there are more than two \cr
#'   \code{plot(x, which = "balance")} \tab absolute standardised mean difference of every covariate before and after weighting; \code{reference = FALSE} omits the line at 0.1 \cr
#'   \code{weights(x)} \tab the weight of every row of the data (\code{NA}: not used), without the case weights \cr
#'   \code{plot(x, method = NULL, interval = TRUE, reference = TRUE, legend = TRUE, col, lwd, title, subtitle, xlab, ylab, caption)} \tab adjusted risk curves with their bands (\code{interval = FALSE} omits them, \code{reference = FALSE} omits the dotted lines at the evaluation times); every text is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
#'   \code{as.data.frame(x, what)} \tab \code{"risk"}, \code{"contrast"}, \code{"curve"}, \code{"balance"} or \code{"weights"} (row, treatment, propensity scores and weight of every subject) \cr
#'   \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file} \cr
#'   \code{\link{sx_references}(x)} \tab the references of the methods \cr
#' }
#' @references
#' \emph{Standardisation and causal inference}
#'
#' Robins J (1986) A new approach to causal inference in mortality studies with a sustained exposure
#' period: application to control of the healthy worker survivor effect. Math Model 7:1393-1512.
#'
#' Hernan MA, Robins JM (2020) Causal Inference: What If. Chapman and Hall/CRC.
#'
#' Ozenne BMH, Scheike TH, Staerk L, Gerds TA (2020) On the estimation of average treatment effects
#' with right-censored time to event outcome and competing risks. Biom J 62:751-763.
#'
#' Bang H, Robins JM (2005) Doubly robust estimation in missing data and causal inference models.
#' Biometrics 61:962-972.
#'
#' Tsiatis AA (2006) Semiparametric Theory and Missing Data. Springer.
#'
#' Bai X, Tsiatis AA, O'Brien SM (2013) Doubly-robust estimators of treatment-specific survival
#' distributions in observational studies with stratified sampling. Biometrics 69:830-839.
#'
#' \emph{Inverse probability of treatment weighting}
#'
#' Cole SR, Hernan MA (2004) Adjusted survival curves with inverse probability weights. Comput Methods
#' Programs Biomed 75:45-49.
#'
#' Neumann A, Billionnet C (2016) Covariate adjustment of cumulative incidence functions for
#' competing risks data using inverse probability of treatment weighting. Comput Methods Programs
#' Biomed 129:63-70.
#'
#' Austin PC, Stuart EA (2015) Moving towards best practice when using inverse probability of
#' treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in
#' observational studies. Stat Med 34:3661-3679.
#'
#' \emph{Target populations}
#'
#' Li F, Morgan KL, Zaslavsky AM (2018) Balancing covariates via propensity score weighting. J Am Stat Assoc 113:390-400.
#'
#' Li F, Li F (2019) Propensity score weighting for causal inference with multiple treatments. Ann Appl Stat 13:2389-2415.
#'
#' Li L, Greene T (2013) A weighting analogue to pair matching in propensity score analysis. Int J Biostat 9:215-234.
#'
#' Yoshida K, Hernandez-Diaz S, Solomon DH, et al. (2017) Matching weights to simultaneously compare three treatment groups:
#' comparison to three-way matching. Epidemiology 28:387-395.
#'
#' Mao H, Li L, Greene T (2019) Propensity score weighting analysis and treatment effect discovery. Stat Methods Med Res 28:2439-2454.
#'
#' Cheng C, Li F, Thomas LE, Li F (2022) Addressing extreme propensity scores in estimating counterfactual survival functions via the
#' overlap weights. Am J Epidemiol 191:1140-1151.
#'
#' Zeng S, Li F, Hu L, Li F (2023) Propensity score weighting analysis of survival outcomes using pseudo-observations. Stat Sin 33:2161-2184.
#'
#' Chernozhukov V, Chetverikov D, Demirer M, et al. (2018) Double/debiased machine learning for treatment and structural parameters.
#' Econom J 21:C1-C68.
#'
#' Ho DE, Imai K, King G, Stuart EA (2011) MatchIt: nonparametric preprocessing for parametric causal inference. J Stat Softw 42(8):1-28.
#'
#' \emph{Bootstrap}
#'
#' Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall.
#'
#' All references: \code{sx_references("adjusted_risk")}.
#' @seealso
#' \code{\link{predict.SurvX}} (risks of given subjects), \code{\link{time_effects}},
#' \code{\link{km}}, \code{\link{aj}}, \code{\link{rmst}}.
#' @examples
#' set.seed(2)
#' n <- 400
#' age <- rnorm(n)
#' trt <- rbinom(n, 1, plogis(0.8 * age))                 # older patients treated more often
#' t <- rexp(n, 0.2 * exp(-0.5 * trt + 0.7 * age)); cens <- runif(n, 0, 8)
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
#'                 trt = factor(trt, 0:1, c("control", "treated")), age = age)
#'
#' fit <- cox(Event(time, status) ~ trt + age, data = d)
#' ar <- adjusted_risk(fit, d, "trt", times = c(2, 5), method = "both", B = 0)
#' ar
#' plot(ar)
#'
#' ## the patients for whom the choice of treatment was open: overlap weights
#' ov <- adjusted_risk(fit, d, "trt", times = c(2, 5), method = "ipw", B = 0, estimand = "overlap")
#' ov
#' plot(ov, which = "propensity")
#' plot(ov, which = "balance")
#'
#' ## the marginal hazard ratio in the same population
#' d$w <- weights(ov); d$id <- seq_len(n)
#' cox(Event(time, status) ~ trt + cluster(id), data = d, weights = d$w)
#'
#' ## matching by another package: its weights and matched sets go into the model
#' if (requireNamespace("MatchIt", quietly = TRUE)) {
#'   m <- MatchIt::match.data(MatchIt::matchit(trt ~ age, data = d, caliper = 0.1))
#'   print(cox(Event(time, status) ~ trt + cluster(subclass), data = m, weights = m$weights))
#' }
#'
#' \donttest{
#' ## with bootstrap intervals
#' ar_b <- adjusted_risk(fit, d, "trt", times = c(2, 5), B = 200)
#' ar_b
#' report(ar_b, file = tempfile(fileext = ".html"))
#'
#' ## competing risks: cumulative incidence of the first type of event by group
#' set.seed(3)
#' n <- 400
#' g <- factor(sample(c("A", "B", "C"), n, TRUE))
#' t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8)
#' d2 <- data.frame(g, time = pmin(t1, t2, cens))
#' d2$status <- ifelse(d2$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' adjusted_risk(fg(Event(time, status) ~ g, data = d2, cause = 1),
#'               d2, "g", times = c(1, 2, 5), B = 50)
#' }
#' @aliases AdjustedRisk
#' @export
adjusted_risk <- function(fit, data, treatment, times = NULL, cause = 1L, method = c("gformula", "ipw", "both", "aiptw", "all"),
                          ps_formula = NULL, trim = 0, B = 200L, seed = NULL, rng = c("R", "core"), level = 0.95, reference = NULL,
                          censoring = NULL, augment = TRUE, threads = 2L,
                          estimand = c("ATE", "ATT", "ATC", "overlap", "matching"), focal = NULL) {
  .sx_check_args()
  .check_threads(threads)
  if (!missing(data)) data <- .sx_data(data)
  seed <- .resolve_seed(seed, rng, need = B > 0L)
  cl <- match.call()
  method <- match.arg(method); estimand <- match.arg(estimand)
  # results of ROC analyses are not models with a treatment (project rule 13)
  for (cls in list(list(SurvXROC, "roc_curve()"), list(SurvXMultiROC, "roc_multiclass()"), list(SurvXROCReg, "roc_reg()")))
    if (S7::S7_inherits(fit, cls[[1L]]))
      stop("adjusted_risk() needs a fitted outcome model (cox(), fg(), csc(), parsurv() or directcif()); the result of ", cls[[2L]],
           " describes the accuracy of a predictor and has no treatment to adjust for", call. = FALSE)
  if (S7::S7_inherits(fit, SurvXCoherentCIF))
    stop("adjusted_risk() needs a fitted outcome model; the result of cif_coherent() holds predicted curves: apply ",
         "adjusted_risk() to the fit of one cause", call. = FALSE)
  if (S7::S7_inherits(fit)) .no_ic(fit, "adjusted_risk()")
  if (missing(data) || !is.data.frame(data)) stop("data: give the data frame the model was fitted to", call. = FALSE)
  if (missing(treatment) || !is.character(treatment) || length(treatment) != 1L || !treatment %in% names(data))
    stop("treatment: the name of a column of data, for example treatment = \"arm\"", call. = FALSE)
  if (!is.numeric(trim) || length(trim) != 1L || trim < 0 || trim >= 0.5) stop("trim must be a number in [0, 0.5)", call. = FALSE)
  if (!is.logical(augment) || length(augment) != 1L || is.na(augment)) stop("augment must be TRUE or FALSE", call. = FALSE)
  if (!is.null(censoring) && !method %in% c("aiptw", "all")) stop("censoring is the censoring model of method = \"aiptw\"", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  B <- as.integer(B)
  if (length(B) != 1L || is.na(B) || B < 0L) stop("B must be 0 or a number of bootstrap samples", call. = FALSE)
  if (B > 0L && B < 20L) stop("B: use at least 20 bootstrap samples (200 or more for intervals)", call. = FALSE)
  if (!missing(threads) && !S7::S7_inherits(fit, ParCSCFit))
    warning("threads = has no effect here: only the predictions of a parametric csc() fit are computed on several threads", call. = FALSE)
  info <- .ar_info(fit, as.integer(cause), threads = threads)
  if (!is.null(info$at) && !isTRUE(info$base@converged))
    stop("the cifreg_binom() model did not converge, so its risks cannot be standardised: fit it at an earlier time, with fewer covariates or modifiers, ",
         "or with fewer levels of the exposure; print(fit) gives the reason", call. = FALSE)
  vars <- unique(c(info$vars, treatment))
  miss <- setdiff(vars, names(data))
  if (length(miss)) stop("data does not have the variables of the model: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!treatment %in% info$vars) stop("the treatment '", treatment, "' is not a covariate of the model", call. = FALSE)
  keep <- stats::complete.cases(data[, vars, drop = FALSE])
  d <- data[keep, , drop = FALSE]
  if (nrow(d) != length(info$time)) stop("data does not match the model: ", nrow(d), " complete rows, ", length(info$time),
                                         " in the model. Give the data frame the model was fitted to.", call. = FALSE)
  a <- d[[treatment]]
  lev <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(as.character(a)))
  if (length(lev) < 2L) stop("the treatment has fewer than two values", call. = FALSE)
  if (length(lev) > 10L) stop("the treatment has more than 10 values; adjusted_risk() is for a categorical treatment", call. = FALSE)
  if (!is.null(reference)) {
    if (!as.character(reference) %in% lev) stop("reference must be one of: ", paste(lev, collapse = ", "), call. = FALSE)
    lev <- c(as.character(reference), setdiff(lev, as.character(reference)))
  }
  tg <- .ar_target(estimand, focal, lev, treatment, trim)
  info$cluster <- .ar_cluster(info)
  ev <- info$time[info$status == info$cause]
  if (length(ev) < 5L) stop("too few events of the cause of interest", call. = FALSE)
  if (!is.null(info$at)) {                                # a model of chosen times: the risks at these times, no curve between them
    if (is.null(times)) times <- info$at
    if (!is.numeric(times) || !all(times %in% info$at))
      stop("times: the cifreg_binom() model was fitted for the cumulative incidence at time", if (length(info$at) > 1L) "s", " ",
           paste(format(info$at, trim = TRUE), collapse = ", "), " only; leave times out, or fit the model at the times you need", call. = FALSE)
  }
  times <- sort(unique(times %||% .sx_signif(.sx_quantile(ev, c(0.25, 0.5, 0.75), type = 1L), 2L)))
  if (any(!is.finite(times)) || any(times <= 0)) stop("times must be positive numbers", call. = FALSE)
  grid <- if (is.null(info$at)) .sx_seq(0, max(ev), 61L)[-1L]
  tt <- sort(unique(c(times, grid)))
  # the g-formula needs the treatment model where it defines the target population
  psf <- if (method != "gformula" || tg$code >= 2L) .ar_ps_formula(ps_formula, fit, info, treatment) else NULL
  env <- parent.frame()
  aug <- list(censoring = censoring, augment = augment)
  capped <- FALSE                                     # the cap of the incidences at 1 is reported once, with the part of the curve it concerns
  est <- withCallingHandlers(.ar_estimate(fit, d, info, treatment, lev, tt, method, psf, trim, aug, tg, se = B == 0L), warning = function(w) {
    if (grepl("^cumulative incidence: for [0-9]+ row", conditionMessage(w))) { capped <<- TRUE; invokeRestart("muffleWarning") } })
  boot <- NULL
  if (B > 0L) boot <- withCallingHandlers(.ar_bootstrap(fit, d, treatment, lev, tt, method, psf, trim, B, seed, env, info, aug, tg), warning = function(w) {
    if (grepl("^cumulative incidence: for [0-9]+ row", conditionMessage(w))) { capped <<- TRUE; invokeRestart("muffleWarning") } })
  if (capped) {
    at_times <- FALSE                                 # does the cap touch the requested times themselves?
    withCallingHandlers(try(info$risk(fit, d, times), silent = TRUE), warning = function(w) {
      if (grepl("^cumulative incidence: for [0-9]+ row", conditionMessage(w))) at_times <<- TRUE; invokeRestart("muffleWarning") })
    warning(if (at_times) paste0("cumulative incidence: at some of the requested times the incidences of the causes together passed 1 for some subjects ",
                                 "and were limited to 1 (large hazard increments where very few subjects are at risk); those estimates are not reliable")
            else paste0("cumulative incidence: the incidences of the causes together passed 1 for some subjects at late times of the plotted curve ",
                        "(after most of the follow-up, where very few subjects are at risk) and were limited to 1; the risks at the requested times are not affected, ",
                        "the end of the curve is not reliable"), call. = FALSE)
  }
  out <- .ar_tables(est, boot, lev, times, tt, level)
  if (!is.null(est$ps)) est$ps <- c(est$ps, list(rows = which(keep), nrow = nrow(data), arm = match(as.character(a), lev)))
  AdjustedRisk(model_call = cl, settings = .sx_settings(), fit = fit, treatment = treatment, levels = lev, times = times, cause = info$cause,
               kind = info$kind, method = method, risk = out$risk, contrast = out$contrast, curve = out$curve,
               ps = est$ps, B = B, ok = if (is.null(boot)) 0L else boot$ok, level = level, n = nrow(d),
               ps_formula = psf, estimand = estimand, focal = if (is.na(tg$name)) NULL else tg$name)
}

# the target population of the estimates: code of the core (balancing.hpp) and, for one treatment group, its position (from 0) and name
.ar_target <- function(estimand, focal, lev, treatment, trim) {
  if (!is.null(focal)) {
    if (estimand != "ATT") stop("focal names the treated group of estimand = \"ATT\"; it has no meaning with estimand = \"", estimand, "\"", call. = FALSE)
    if (!is.atomic(focal) || length(focal) != 1L || is.na(focal) || !as.character(focal) %in% lev) stop("focal must be one of: ", paste(lev, collapse = ", "), call. = FALSE)
  } else if (estimand == "ATT" && length(lev) > 2L)
    stop("estimand = \"ATT\" with more than two values of '", treatment, "' needs focal, the value whose subjects are the target population; one of: ",
         paste(lev, collapse = ", "), call. = FALSE)
  if (trim > 0 && estimand %in% c("overlap", "matching"))
    stop("trim must be 0 with estimand = \"", estimand, "\": these weights are between 0 and 1 and have no extreme values to truncate", call. = FALSE)
  name <- switch(estimand, ATT = if (is.null(focal)) lev[2L] else as.character(focal), ATC = lev[1L], NA_character_)
  list(estimand = estimand, code = switch(estimand, ATE = 0L, ATT = , ATC = 1L, overlap = 2L, matching = 3L), name = name,
       focal = if (is.na(name)) 0L else match(name, lev) - 1L)
}

# clusters of the outcome model (cluster() or frailty()) as codes from 0, or NULL
.ar_cluster <- function(info) {
  cl <- if (isTRUE(info$frailty)) info$base@cluster[info$base@cluster_index] else tryCatch(info$base@cluster, error = function(e) NULL)
  if (is.null(cl)) NULL else match(cl, unique(cl)) - 1L
}

# ----------------------------------------------------------------------------------------------
# what the model is and how it predicts the risk of the cause of interest
# ----------------------------------------------------------------------------------------------
.ar_info <- function(fit, cause, threads = 2L) {
  base <- if (S7::S7_inherits(fit, TimeEffects)) fit@fit else fit
  if (.sx_is_landmark_super(base) || S7::S7_inherits(base, LandmarkFit))
    stop("adjusted_risk() does not take a landmark() result: it standardises the risk from the start of follow-up, and a landmark ",
         "model predicts in the window after a landmark; predict(fit, newdata, landmark = ) gives the risks of a supermodel, and ",
         "a model of the whole follow-up (cox(), csc(), fg()) gives adjusted risks", call. = FALSE)
  ok <- S7::S7_inherits(base, CoxFit) || S7::S7_inherits(base, FineGrayFit) || S7::S7_inherits(base, CSCFit) ||
        S7::S7_inherits(base, DirectCIFFit) || S7::S7_inherits(base, ParSurvFit) || S7::S7_inherits(base, ParCSCFit) ||
        S7::S7_inherits(base, CureFit) || S7::S7_inherits(base, FrailtyFit) || S7::S7_inherits(base, SurvXForest)
  joint <- S7::S7_inherits(base, BinRegJointFit); binom <- joint || S7::S7_inherits(base, BinRegFit)
  if (S7::S7_inherits(base, PseudoGLMFit))
    stop("adjusted_risk() does not take a pseudo_glm() fit; cifreg_binom() models the cumulative incidence at the same times, and its fits are standardised here", call. = FALSE)
  ok <- ok || binom
  if (!ok) stop("adjusted_risk() takes a model fitted by cox(), fg(), csc(), directcif(), cifreg_binom(), parsurv(), cure() (also with frailty()), ",
                "rforest() (survival or competing risks) or time_effects(); this is an object of class ", class(base)[1L], call. = FALSE)
  forest <- S7::S7_inherits(base, SurvXForest)
  if (forest && !base@family %in% c("survival", "competing"))
    stop("adjusted_risk() needs a forest of an Event() response; for a numeric outcome and a treatment see causal_forest()", call. = FALSE)
  if (forest && !is.null(base@id)) stop("adjusted_risk() does not support a forest with time-varying covariates (id)", call. = FALSE)
  frail <- S7::S7_inherits(base, FrailtyFit)
  fg_frail <- frail && !is.null(base@fg_cause)                                 # fg() with frailty(): the cumulative incidence of its cause
  single <- S7::S7_inherits(base, CoxFit) || S7::S7_inherits(base, ParSurvFit) || S7::S7_inherits(base, CureFit) || (frail && !fg_frail) || (forest && base@family == "survival")
  if (S7::S7_inherits(base, CoxFit) && !is.null(base@tt))
    stop("models with tt() terms are not supported; use time_effects() and give its result instead", call. = FALSE)
  if (S7::S7_inherits(base, FineGrayFit) || S7::S7_inherits(base, BinRegFit)) cause <- base@cause
  if (joint && !cause %in% seq_len(base@K)) stop("cause must be the number of one cause, between 1 and ", base@K, call. = FALSE)
  if (fg_frail) cause <- base@fg_cause
  if (single) cause <- 1L
  vars <- all.vars(base@terms)
  if (joint) vars <- c(vars, base@exposure, base@modifiers)
  if (binom) vars <- c(vars, unlist(lapply(.sx_slot(base, "offset_terms"), function(o) all.vars(str2lang(o)))))
  if (frail) vars <- c(vars, all.vars(str2lang(base@cluster_var)))
  sv <- tryCatch(base@strata_vars, error = function(e) NULL)
  if (!is.null(sv)) vars <- c(vars, unlist(lapply(sv, function(s) all.vars(str2lang(s)))))
  if (S7::S7_inherits(base, ParSurvFit) && !is.null(base@anc))          # covariates of the shape parameters
    vars <- c(vars, unlist(lapply(base@anc$formulas, all.vars)))
  if (S7::S7_inherits(base, CureFit)) vars <- c(vars, all.vars(base@cure_terms))   # covariates of the cured fraction
  ent <- tryCatch(base@entry, error = function(e) NULL)
  risk <- if (forest) {
    function(f, nd, t) {
      r <- if (f@family == "survival") .rf_predict(f, nd, type = "risk", times = t) else .rf_predict(f, nd, type = "cif", times = t, cause = cause)
      as.matrix(r)
    }
  } else if (frail) {
    # standardisation over the clusters of the population: the frailty integrated out
    function(f, nd, t) .sx_ew("complement", as.matrix(predict(f, nd, times = t, type = "survival", frailty = "marginal")))
  } else if (single) {
    if (S7::S7_inherits(fit, TimeEffects)) function(f, nd, t) .sx_ew("complement", as.matrix(predict(f, nd, times = t)))
    else function(f, nd, t) .sx_ew("complement", as.matrix(predict(f, nd, times = t, type = "survival")))
  } else if (S7::S7_inherits(base, FineGrayFit) && !S7::S7_inherits(fit, TimeEffects)) {
    function(f, nd, t) as.matrix(predict(f, nd, times = t))
  } else if (binom && !joint) {
    function(f, nd, t) matrix(predict(f, nd), ncol = 1L)
  } else if (S7::S7_inherits(base, ParCSCFit) && !S7::S7_inherits(fit, TimeEffects)) {
    function(f, nd, t) as.matrix(predict(f, nd, times = t, cause = cause, threads = threads))
  } else function(f, nd, t) as.matrix(predict(f, nd, times = t, cause = cause))
  cw <- tryCatch(base@weights, error = function(e) NULL)       # case weights of the outcome model: they weight every estimate below
  list(base = base, kind = if (single) "single" else "competing", cause = as.integer(cause), vars = unique(vars),
       time = base@time, status = base@status, entry = ent, risk = risk, frailty = frail, cw = cw, threads = threads,
       at = if (joint) base@times else if (binom) base@horizon)
}

# standardised risks of a cifreg_binom() fit at its times tt with the standard errors of the influence function (survcore/standardise.hpp);
# h: the weight of every subject in the target population (NULL: 1)
.ar_standard <- function(info, d, treatment, lev, tt, h) {
  b <- info$base; K <- length(lev); n <- nrow(d)
  D <- unname(residuals(b)); cl <- info$cluster
  arms <- lapply(lev, function(l) .ar_setarm(d, treatment, l))
  bind <- function(l) do.call(rbind, l)
  hv <- list(as.integer(!is.null(h)), if (is.null(h)) double(1) else as.double(h))
  tail <- function(m) list(nrow(D), 1L, .rm(D), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), psi = double(K * m), se = double(K * m),
                           diff_se = double((K - 1L) * m), lratio_se = double((K - 1L) * m), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (S7::S7_inherits(b, BinRegJointFit)) {
    x <- lapply(arms, function(a) .joint_rows(b, a))
    J <- b@K; M <- length(b@times); E <- bind(lapply(x, `[[`, "E")); Z <- bind(lapply(x, `[[`, "Z"))
    r <- do.call(.C, c(list(SX_binjoint_standard, n, as.integer(J), length(b@exposure_levels), M, as.integer(b@constant), as.integer(unname(.joint_codes[b@effect])), K,
                            as.integer(unlist(lapply(x, `[[`, "level"))), ncol(E), .rm(E), ncol(Z), .rm(Z)), hv, list(as.double(b@coefficients)), tail(M * J)))
    pick <- function(v, k) matrix(aperm(array(v, c(J, M, k)), c(3L, 2L, 1L))[, match(tt, b@times), info$cause], k)
  } else {
    X <- bind(lapply(arms, function(a) .binreg_design(.sx_newX(b, a))))
    r <- do.call(.C, c(list(SX_binreg_standard, n, ncol(X), K, match(b@link, c("logit", "cloglog", "log")) - 1L, .rm(X), as.integer(!is.null(b@offset)),
                            if (is.null(b@offset)) double(1) else as.double(b@offset)), hv, list(as.double(b@coefficients)), tail(1L)))
    pick <- function(v, k) matrix(v, k)
  }
  .sx_rc(r$rc, "standardised risks")
  lse <- ifelse(is.nan(r$lratio_se), NA_real_, r$lratio_se)
  list(risk = pick(r$psi, K), an = list(se = pick(r$se, K), diff_se = pick(r$diff_se, K - 1L), lratio_se = pick(lse, K - 1L)))
}

.ar_ps_formula <- function(ps_formula, fit, info, treatment) {
  if (!is.null(ps_formula)) {
    if (!inherits(ps_formula, "formula") || length(ps_formula) != 3L) stop("ps_formula must be a two-sided formula: treatment ~ covariates", call. = FALSE)
    if (!identical(all.vars(ps_formula[[2L]]), treatment)) stop("the left-hand side of ps_formula must be the treatment", call. = FALSE)
    .sx_no_offset(stats::terms(ps_formula))
    if (treatment %in% all.vars(ps_formula[[3L]])) stop("ps_formula: the treatment cannot be a covariate of its own model", call. = FALSE)
    return(ps_formula)
  }
  lab <- attr(stats::delete.response(info$base@terms), "term.labels")
  lab <- lab[!vapply(lab, function(l) treatment %in% all.vars(str2lang(l)), logical(1))]
  if (S7::S7_inherits(info$base, CureFit)) {                            # covariates of the cured fraction
    lc <- attr(info$base@cure_terms, "term.labels")
    lab <- union(lab, lc[!vapply(lc, function(l) treatment %in% all.vars(str2lang(l)), logical(1))])
  }
  sv <- tryCatch(info$base@strata_vars, error = function(e) NULL)
  if (!is.null(sv)) lab <- c(lab, sv[!vapply(sv, function(s) treatment %in% all.vars(str2lang(s)), logical(1))])
  stats::reformulate(if (length(lab)) lab else "1", response = treatment)
}

# ----------------------------------------------------------------------------------------------
# estimation on one data set: standardisation (g-formula) and inverse probability weighting
# ----------------------------------------------------------------------------------------------
# se: standard errors from the influence functions (not needed for the samples of the bootstrap)
.ar_estimate <- function(fit, d, info, treatment, lev, tt, method, psf, trim, aug = NULL, tg = list(code = 0L, focal = 0L), se = FALSE) {
  out <- list()
  if (!is.null(psf)) { ps <- .ar_ps(d, treatment, lev, psf, trim, info$cw, tg); out$ps <- ps$diag }
  if (method %in% c("gformula", "both", "all")) {
    # weight of every subject in the target population: the members of one treatment group, or the tilting function
    h <- switch(tg$code + 1L, NULL, as.numeric(as.character(d[[treatment]]) == tg$name), ps$h, ps$h)
    if (!is.null(h) && !is.null(info$cw)) h <- .sx_ew("mul", h, info$cw)
    if (se && !is.null(info$at) && tg$code < 2L) {        # overlap and matching: the weights h are estimated, only the bootstrap covers it
      r <- .ar_standard(info, d, treatment, lev, tt, if (is.null(h)) info$cw else h)
      out$gformula <- r$risk; out$gformula_an <- r$an
    } else out$gformula <- matrix(vapply(lev, function(l) {
      r <- info$risk(fit, .ar_setarm(d, treatment, l), tt)
      .ar_wmeans(r, if (is.null(h)) info$cw else h)
    }, numeric(length(tt))), length(lev), byrow = TRUE)
  }
  if (method != "gformula") {
    if (method %in% c("ipw", "both", "all") && se) {
      r <- .ar_balanced_cif(info, ps, match(as.character(d[[treatment]]), lev) - 1L, length(lev), tt, tg)
      out$ipw <- r$risk
      out$ipw_an <- r$an
    } else if (method %in% c("ipw", "both", "all")) {
      a <- as.character(d[[treatment]])
      ww <- if (is.null(info$cw)) ps$w else .sx_ew("mul", ps$w, info$cw)     # case weight times stabilised weight
      out$ipw <- matrix(vapply(lev, function(l) {
        i <- a == l
        .ar_wcif(info$time[i], info$status[i], if (is.null(info$entry)) NULL else info$entry[i], ww[i], info$cause, tt)
      }, numeric(length(tt))), length(lev), byrow = TRUE)
    }
    if (method %in% c("aiptw", "all")) {
      ai <- .ar_aiptw(fit, d, info, treatment, lev, tt, ps, aug, tg, se)
      out$aiptw <- ai$risk
      out$aiptw_an <- ai$an
      out$cens_fit <- ai$cens
    }
  }
  out
}

# column means of the matrix M of risks (rows = subjects) weighted by the case weights cw (NULL: as colMeans with na.rm): the weighted mean
# is the plain mean of the rows multiplied by cw / mean(cw), so the arithmetic is done by the core
.ar_wmeans <- function(M, cw) {
  if (is.null(cw)) return(.sx_colmeans(M, na.rm = TRUE))
  ok <- stats::complete.cases(M)
  M <- M[ok, , drop = FALSE]
  u <- .sx_ew("div", cw[ok], .sx_reduce("mean", cw[ok]))
  .sx_colmeans(.sx_ew("mul", M, matrix(u, nrow(M), ncol(M))))
}

# weighted Aalen-Johansen estimates of all treatment groups with the standard errors of the influence functions (survcore/balancing.hpp)
.ar_balanced_cif <- function(info, ps, arm, K, tt, tg) {
  n <- length(arm); nt <- length(tt); cw <- info$cw; cl <- info$cluster
  r <- .C(SX_balanced_cif, as.integer(n), ncol(ps$X), as.integer(K), .rm(ps$X), .rm(ps$P), as.integer(arm), as.double(info$time), as.integer(info$status),
          as.integer(!is.null(info$entry)), if (is.null(info$entry)) double(1) else as.double(info$entry), as.integer(info$cause), tg$code, tg$focal,
          as.double(ps$w), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else cl,
          as.integer(nt), as.double(tt), psi = double(K * nt), se = double(K * nt), diff_se = double((K - 1L) * nt), lratio_se = double((K - 1L) * nt),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "weighted cumulative incidence")
  lse <- ifelse(is.nan(r$lratio_se), NA_real_, r$lratio_se)
  list(risk = .matrix_rm(r$psi, K, nt), an = list(se = .matrix_rm(r$se, K, nt), diff_se = .matrix_rm(r$diff_se, K - 1L, nt), lratio_se = .matrix_rm(lse, K - 1L, nt)))
}

# the variables of a nuisance model must be known for every subject of the outcome model
.ar_complete <- function(rhs, d, what, env) {
  lost <- .sx_newdata_lacks(all.vars(rhs), d, env, NULL)
  if (length(lost)) stop(what, ": not a column of data: ", paste(lost, collapse = ", "), call. = FALSE)
  v <- intersect(all.vars(rhs), names(d))
  bad <- v[vapply(d[v], anyNA, logical(1))]
  if (length(bad)) stop(what, ": missing values in ", paste(bad, collapse = ", "), " for subjects of the outcome model; fit the outcome model to the rows ",
                        "without missing values and give the same rows in data", call. = FALSE)
}

# multinomial (binary: logistic) model of the treatment, weights for the target population tg, balance and weight
# diagnostics: computed by the C++ core (survcore/adjust.hpp); cw: case weights of the outcome model (NULL: none)
.ar_ps <- function(d, treatment, lev, psf, trim, cw = NULL, tg = list(code = 0L, focal = 0L)) {
  .ar_complete(psf[[3L]], d, "ps_formula", environment(psf))
  environment(psf) <- .sx_specials_env(environment(psf))          # strata() of the outcome model is a factor here, with or without 'survival' attached
  mf <- stats::model.frame(psf, d, na.action = stats::na.pass)
  X <- stats::model.matrix(psf, mf)
  a <- factor(as.character(d[[treatment]]), levels = lev)
  P <- .ar_mlogit(X, a, cw)
  n <- nrow(X); K <- length(lev); ai <- as.integer(a) - 1L
  if (all(P[cbind(seq_len(n), ai + 1L)] > 0.999))
    warning("treatment model: the covariates of ", paste(deparse(psf, width.cutoff = 500L), collapse = " "), " separate the treatment values completely: no subject could have ",
            "received another value (positivity does not hold), and the weights cannot adjust for them; leave the covariate that determines the treatment out", call. = FALSE)
  hc <- as.integer(!is.null(cw)); cwv <- if (is.null(cw)) double(1) else as.double(cw)
  rw <- .C(SX_balancing_weights, as.integer(n), as.integer(K), .rm(P), ai, tg$code, tg$focal, as.double(trim), w = double(n), h = double(n), hc, cwv, rc = integer(1),
           NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(rw$rc, "treatment weights")
  w <- rw$w
  Xc <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  q <- ncol(Xc)
  rb <- .C(SX_balance, as.integer(n), as.integer(q), .rm(Xc), ai, as.integer(K), as.double(w), .rm(P),
           before = double(max(1L, (K - 1L) * q)), after = double(max(1L, (K - 1L) * q)), size = double(K), ess = double(K),
           max_weight = double(K), ps_min = double(K), ps_max = double(K), hc, cwv, rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(rb$rc, "balance")
  na <- function(v) ifelse(is.nan(v), NA_real_, v)
  smd <- if (q) do.call(rbind, lapply(seq_len(K - 1L), function(j) {
    k <- (j - 1L) * q + seq_len(q)
    data.frame(covariate = colnames(Xc), level = lev[j + 1L], before = na(rb$before[k]), after = na(rb$after[k]),
               stringsAsFactors = FALSE, row.names = NULL)
  })) else NULL
  diag <- list(ps_range = matrix(c(rb$ps_min, rb$ps_max), K, 2L, dimnames = list(lev, NULL)),
               weights = data.frame(level = lev, n = as.integer(rb$size), ess = rb$ess, max_weight = rb$max_weight, row.names = NULL),
               smd = smd, trim = trim, weight = w, propensity = P)
  list(w = w, h = rw$h, P = P, X = X, diag = diag)
}

# multinomial logistic regression (C++ core); returns the n x K matrix of probabilities
.ar_mlogit <- function(X, a, cw = NULL) {
  K <- nlevels(a); n <- nrow(X); p <- ncol(X)
  r <- .C(SX_mlogit, as.integer(n), as.integer(p), .rm(X), as.integer(a) - 1L, as.integer(K), P = double(n * K),
          iterations = integer(1), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "treatment model")
  .matrix_rm(r$P, n, K, list(NULL, levels(a)))
}

# weighted Aalen-Johansen estimate of the cumulative incidence of cause k (one event type: 1 - KM)
.ar_wcif <- function(time, status, entry, w, k, tt) {
  n <- length(time)
  r <- .C(SX_weighted_cif, as.integer(n), as.double(time), as.integer(status), as.integer(!is.null(entry)),
          if (is.null(entry)) double(1) else as.double(entry), as.double(w), as.integer(k), length(tt), as.double(tt),
          out = double(length(tt)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "weighted cumulative incidence")
  r$out
}

# ----------------------------------------------------------------------------------------------
# bootstrap: the outcome model (and the treatment model) refitted in every sample
# ----------------------------------------------------------------------------------------------
.ar_refit <- function(fit, d, env, rows = NULL) {
  if (S7::S7_inherits(fit, TimeEffects)) {
    inner <- .ar_refit(fit@fit, d, env, rows)
    cl <- fit@model_call
    cl$fit <- quote(.ar_inner); cl$bootstrap <- 0L
    e <- new.env(parent = env); e$.ar_inner <- inner
    return(eval(cl, e))
  }
  cl <- fit@model_call
  if (is.null(cl$data)) stop("the model call has no 'data' argument; refit the model with data = ", call. = FALSE)
  cl$data <- quote(.ar_data)
  e <- new.env(parent = env); e$.ar_data <- d
  # case weights are values of the call, not variables of the data: they travel with their rows (cox(), fg())
  w <- tryCatch(fit@weights, error = function(e) NULL)
  if (is.null(w) && !is.null(cl$weights))
    stop("the model does not hold its case weights, so that they cannot follow the rows of a bootstrap sample; use B = 0", call. = FALSE)
  if (!is.null(w) && !is.null(cl$weights)) {
    if (is.null(rows)) stop("case weights need the rows of the resample", call. = FALSE)
    cl$weights <- quote(.ar_weights); e$.ar_weights <- w[rows]
  }
  eval(cl, e)
}

.ar_bootstrap <- function(fit, d, treatment, lev, tt, method, psf, trim, B, seed, env, info, aug = NULL, tg = list(code = 0L, focal = 0L)) {
  # clusters are resampled whole: those of cluster() (robust variance) and of frailty()
  cl <- info$cluster %||% seq_len(nrow(d))
  ids <- unique(cl)
  rows_of <- split(seq_along(cl), match(cl, ids))
  # frailty: a cluster drawn twice enters the refit as two clusters, so the cluster variable is
  # recoded in every sample (only when it is a plain column of the data)
  fv <- if (isTRUE(info$frailty) && info$base@cluster_var %in% names(d)) info$base@cluster_var else NULL
  w0 <- tryCatch(info$base@weights, error = function(e) NULL)
  if (!is.null(w0) && length(w0) != nrow(d))
    stop("the bootstrap with case weights needs a data set without missing values in the model variables (the weights are one per row of data)", call. = FALSE)
  draws <- .sx_resample(length(ids), B, seed)
  res <- lapply(seq_len(B), function(b) {
    draw <- draws[b, ]
    rows <- unlist(rows_of[draw], use.names = FALSE)
    db <- d[rows, , drop = FALSE]
    if (!is.null(fv)) db[[fv]] <- rep(seq_along(draw), lengths(rows_of[draw]))
    if (any(table(factor(as.character(db[[treatment]]), levels = lev)) == 0L)) return(NULL)
    tryCatch(suppressWarnings({
      fb <- .ar_refit(fit, db, env, rows)
      ib <- .ar_info(fb, info$cause, info$threads)
      e <- .ar_estimate(fb, db, ib, treatment, lev, tt, method, psf, trim, aug, tg)
      e[c("gformula", "ipw", "aiptw")]
    }), error = function(e) NULL)
  })
  res <- Filter(Negate(is.null), res)
  list(res = res, ok = length(res), B = B)
}

# ----------------------------------------------------------------------------------------------
# tables of risks, contrasts and curves
# ----------------------------------------------------------------------------------------------
.ar_tables <- function(est, boot, lev, times, tt, level) {
  ms <- intersect(c("gformula", "ipw", "aiptw"), names(est))
  zq <- .sx_qnorm(.sx_upper_prob(level))
  # normal limits of a quantity restricted to [lo, hi] (the influence-function intervals of AIPTW)
  nlim <- function(est, se, lo = -Inf, hi = Inf) list(lower = .sx_ew("pmax", .sx_ew("sub", est, .sx_ew("mul", se, zq)), lo),
                                                       upper = .sx_ew("pmin", .sx_ew("add", est, .sx_ew("mul", se, zq)), hi))
  have_b <- !is.null(boot) && boot$ok >= max(10L, boot$B / 2)
  pick <- function(m) if (have_b) lapply(boot$res, `[[`, m) else NULL
  # standard deviation and percentile limits of every column of the B x m draws (C++ core)
  bsum <- function(draws, nb, m, finite_only = FALSE) .sx_boot_summary(draws, nb, m, level, finite_only)
  risk <- list(); con <- list(); curve <- list()
  for (m in ms) {
    R <- est[[m]]                                   # levels x tt
    bs <- pick(m)
    arr <- if (have_b) simplify2array(bs) else NULL # levels x tt x B
    nb <- if (have_b) dim(arr)[3L] else 0L
    an <- if (is.null(boot)) est[[paste0(m, "_an")]]      # standard errors from the influence functions (weighting and AIPTW)
    for (i in seq_along(lev)) {
      # draws of level i as a B x tt matrix in row-major order: arr[i, , ] column by column
      sm <- if (have_b) bsum(arr[i, , ], nb, length(tt))
            else if (!is.null(an)) c(list(sd = an$se[i, ]), nlim(R[i, ], an$se[i, ], 0, 1))
            else list(sd = rep(NA_real_, length(tt)), lower = rep(NA_real_, length(tt)), upper = rep(NA_real_, length(tt)))
      df <- data.frame(method = m, level = lev[i], time = tt, risk = R[i, ], se = sm$sd, lower = sm$lower, upper = sm$upper,
                       stringsAsFactors = FALSE)
      curve[[length(curve) + 1L]] <- df
      risk[[length(risk) + 1L]] <- df[df$time %in% times, , drop = FALSE]
    }
    for (i in seq_along(lev)[-1L]) {
      j <- tt %in% times
      dd <- .sx_ew("sub", R[i, j], R[1L, j]); rr <- .sx_ew("div", R[i, j], R[1L, j])
      if (have_b) {
        D <- .sx_ew("sub", arr[i, j, ], arr[1L, j, ]); Q <- .sx_ew("logratio", arr[i, j, ], arr[1L, j, ])
        sd_ <- bsum(D, nb, sum(j)); sq <- bsum(Q, nb, sum(j), TRUE)
        sdd <- sd_$sd; dlo <- sd_$lower; dhi <- sd_$upper; rlo <- .sx_ew("exp", sq$lower); rhi <- .sx_ew("exp", sq$upper)
        p <- .sx_ew("pvalue", dd, sdd)
      } else if (!is.null(an)) {
        sdd <- an$diff_se[i - 1L, j]
        nl <- nlim(dd, sdd, -1, 1); dlo <- nl$lower; dhi <- nl$upper
        ll <- an$lratio_se[i - 1L, j]
        rlo <- .sx_ew("mul", rr, .sx_ew("exp", .sx_ew("neg", .sx_ew("mul", ll, zq))))
        rhi <- .sx_ew("mul", rr, .sx_ew("exp", .sx_ew("mul", ll, zq)))
        p <- .sx_ew("pvalue", dd, sdd)
      } else { sdd <- dlo <- dhi <- rlo <- rhi <- p <- rep(NA_real_, sum(j)) }
      con[[length(con) + 1L]] <- data.frame(method = m, level = lev[i], reference = lev[1L], time = tt[j], difference = dd, se = sdd,
                                            lower = dlo, upper = dhi, ratio = rr, ratio_lower = rlo, ratio_upper = rhi, p = p,
                                            stringsAsFactors = FALSE)
    }
  }
  list(risk = do.call(rbind, risk), contrast = do.call(rbind, con), curve = do.call(rbind, curve))
}

# ----------------------------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------------------------
.ar_mname <- function(m, estimand = "ATE") {
  if (estimand == "ATE" || m == "gformula")
    return(c(gformula = "standardisation (g-formula)", ipw = "inverse probability of treatment weighting",
             aiptw = "augmented inverse probability of treatment weighting (AIPTW)")[[m]])
  paste0(if (m == "ipw") "propensity score weighting (" else "augmented propensity score weighting (", estimand, " weights)")
}
# short names, for panels side by side
.ar_short <- function(m, estimand = "ATE") if (estimand == "ATE" || m == "gformula") c(gformula = "g-formula", ipw = "IPW", aiptw = "AIPTW")[[m]] else
  c(ipw = "Weighting", aiptw = "Augmented weighting")[[m]]

# the population that the estimates refer to
.ar_population <- function(x) switch(x@estimand,
  ATE = "all subjects (average treatment effect, ATE)",
  ATT = paste0("the subjects with ", x@treatment, " = ", x@focal, " (effect in the treated, ATT)"),
  ATC = paste0("the subjects with ", x@treatment, " = ", x@focal, " (effect in the controls, ATC)"),
  overlap = "the subjects who could have received any of the treatments (overlap weights, ATO)",
  matching = "the subjects whom matching on the propensity score would keep (matching weights, ATM)")

.ar_lines <- function(x, detail = FALSE) {
  known <- function(m) any(is.finite(x@risk$se[x@risk$method == m]))       # an interval was computed for this method
  what <- if (x@kind == "single") "risk of the event (1 - survival)" else paste0("cumulative incidence of cause ", x@cause)
  lv <- .pct(x@level)
  out <- c(paste0("Adjusted absolute risks: ", what),
           paste0("  Treatment: ", x@treatment, " (", paste(x@levels, collapse = ", "), "; reference ", x@levels[1L], ")   subjects: ", x@n),
           paste0("  Method: ", paste(vapply(intersect(c("gformula", "ipw", "aiptw"), unique(x@risk$method)), .ar_mname, character(1), x@estimand), collapse = " and ")),
           paste0("  Target population: ", .ar_population(x)),
           if (S7::S7_inherits(x@fit, FrailtyFit) && "gformula" %in% x@risk$method)
             paste0("  Outcome model with shared frailty (", x@fit@cluster_var, "): risks averaged over the frailty distribution ",
                    "(marginal); clusters resampled whole in the bootstrap"),
           if (x@B > 0L) paste0("  Intervals: percentile bootstrap, ", x@ok, " of ", x@B, " samples (models refitted in every sample)")
           else if (!any(vapply(unique(x@risk$method), known, NA))) "  Intervals: none (B = 0); use B = 200 or more"
           else paste0("  Intervals: Wald from the influence function (",
                       paste(c(if (known("gformula")) "g-formula: with the estimation of the outcome model and of its censoring weights",
                               if ("ipw" %in% x@risk$method) paste0(if (x@estimand == "ATE") "IPW" else "weighting", ": with the estimation of the treatment model"),
                               if ("aiptw" %in% x@risk$method) if (x@estimand == "ATE") "AIPTW: the models treated as known" else
                                 "augmented weighting: with the estimation of the treatment model"), collapse = "; "), ")",
                       if ("gformula" %in% x@risk$method && !known("gformula")) "; none for the g-formula", " (B = 0); use B = 200 or more for bootstrap intervals"), "")
  for (m in unique(x@risk$method)) {
    hasci <- x@B > 0L || known(m)
    r <- x@risk[x@risk$method == m, , drop = FALSE]
    tab <- data.frame(time = format(r$time), level = r$level, risk = .num(r$risk, 3L),
                      ci = if (hasci) .ci_text(r$lower, r$upper, 3L) else "-", check.names = FALSE)
    names(tab)[4L] <- paste0(lv, " CI")
    out <- c(out, paste0("Risk by treatment, ", .ar_mname(m, x@estimand)), .table_lines(tab), "")
    cc <- x@contrast[x@contrast$method == m, , drop = FALSE]
    ct <- data.frame(time = format(cc$time), contrast = paste0(cc$level, " vs ", cc$reference),
                     difference = .num(cc$difference, 3L), ci = if (hasci) .ci_text(cc$lower, cc$upper, 3L) else "-",
                     ratio = .num(cc$ratio, 2L), rci = if (hasci) .ci_text(cc$ratio_lower, cc$ratio_upper) else "-",
                     p = .pval(cc$p), check.names = FALSE)
    names(ct)[c(4L, 6L)] <- c(paste0(lv, " CI"), paste0(lv, " CI "))
    out <- c(out, "Risk difference and risk ratio", .table_lines(ct), "")
  }
  # reading at the last time
  tl <- max(x@times)
  m1 <- unique(x@risk$method)[1L]
  r <- x@risk[x@risk$method == m1 & x@risk$time == tl, , drop = FALSE]
  cc <- x@contrast[x@contrast$method == m1 & x@contrast$time == tl, , drop = FALSE]
  out <- c(out, "Reading:",
           paste0("- At t = ", format(tl), if (x@estimand == "ATE") ", had everyone had " else ", had everyone in the target population had ", x@treatment, " = ", r$level, ", the ",
                  if (x@kind == "single") "risk" else "cumulative incidence", " would have been ", .num(.sx_pct(r$risk), 1L), "%.", collapse = NULL))
  for (i in seq_len(nrow(cc))) {
    sig <- if ((x@B > 0L || known(m1)) && is.finite(cc$lower[i])) {
      if (cc$lower[i] > 0 || cc$upper[i] < 0) "; the interval excludes 0" else "; the interval includes 0, so no difference is shown"
    } else ""
    out <- c(out, paste0("- ", cc$level[i], " vs ", cc$reference[i], ": ", if (cc$difference[i] >= 0) "+" else "",
                         .num(.sx_pct(cc$difference[i]), 1L), " percentage points", if (x@B > 0L || known(m1)) paste0(" (", lv, " CI ",
                         .num(.sx_pct(cc$lower[i]), 1L), " to ", .num(.sx_pct(cc$upper[i]), 1L), ")") else "", sig, "."))
  }
  ms_ <- unique(x@risk$method)
  if (length(ms_) >= 2L) {
    g <- x@risk[x@risk$method == ms_[1L], ]
    dv <- unlist(lapply(ms_[-1L], function(mm) {
      w <- x@risk[x@risk$method == mm, ]
      .sx_ew("sub", g$risk, w$risk[match(paste(g$level, g$time), paste(w$level, w$time))])
    }))
    dmax <- .sx_reduce("maxabs", dv, TRUE)
    noadj <- identical(attr(stats::terms(x@ps_formula), "term.labels"), character(0))
    out <- c(out, paste0("- The methods differ by at most ", .num(.sx_pct(dmax), 1L), " percentage points: ",
                         if (dmax < 0.02) "they agree, so the conclusion does not hinge on the outcome or the treatment model."
                         else if (dmax < 0.05) "they agree reasonably; the methods rest on different models (outcome vs treatment)."
                         else "a notable difference; the methods rest on different models, so check both (ph_test(), time_effects(), balance)."),
             if (noadj) "- There are no other covariates, so IPW is the unadjusted Kaplan-Meier / Aalen-Johansen estimate by group; a difference from the g-formula reflects the fit of the outcome model (for example proportional hazards).")
  }
  if (!is.null(x@ps)) {
    wt <- x@ps$weights
    out <- c(out, "", "Treatment model: balance and weights",
             .table_lines(data.frame(level = wt$level, n = wt$n, `effective n` = .num(wt$ess, 0L), `largest weight` = .num(wt$max_weight, 1L),
                                     check.names = FALSE)))
    if (!is.null(x@ps$smd)) {
      s <- x@ps$smd
      out <- c(out, paste0("  largest standardised mean difference: ", .num(.sx_reduce("maxabs", s$before, TRUE), 2L), " before, ",
                           .num(.sx_reduce("maxabs", s$after, TRUE), 2L), " after weighting (below 0.1 is usually taken as balanced)"))
      if (detail) out <- c(out, .table_lines(data.frame(covariate = s$covariate, level = s$level, before = .num(s$before, 3L), after = .num(s$after, 3L))))
    }
    pr <- x@ps$ps_range
    if (x@estimand %in% c("overlap", "matching")) {
      if (any(pr[, 1L] < 0.025 | pr[, 2L] > 0.975))
        out <- c(out, "  Note: some propensity scores are near 0 or 1; those subjects have almost no weight in this target population.")
    } else if (any(pr[, 1L] < 0.025 | pr[, 2L] > 0.975))
      out <- c(out, "  Note: some propensity scores are near 0 or 1 (positivity is doubtful); consider trim = 0.01 or estimand = \"overlap\".")
  }
  out <- c(out, "", "Assumptions:",
           "- No unmeasured confounding: the covariates of the model include every common cause of treatment and outcome.",
           if (x@estimand %in% c("ATE")) "- Positivity: every subject could have received every treatment."
           else if (!is.null(x@focal)) paste0("- Positivity: every subject with ", x@treatment, " = ", x@focal, " could have received every other treatment.")
           else "- Positivity: some subjects could have received every treatment; those who could not count little or not at all.",
           if (x@estimand %in% c("overlap", "matching"))
             "- A correct treatment model: it defines the target population, so that no method is doubly robust here; the outcome model of the augmented estimator makes it more precise."
           else "- A correct outcome model (g-formula) or treatment model (IPW); method = \"both\" compares the two. AIPTW stays consistent when the outcome model or the treatment model is wrong, provided the other one and the censoring model are right.",
           if (x@kind == "competing") "- The contrast is on the cumulative incidence (total effect through all causes), not on a rate.")
  c(out, "", .method_lines(.method_keys(x)))
}

S7::method(print, AdjustedRisk) <- function(x, ...) { cat(.ar_lines(x, FALSE), sep = "\n"); invisible(x) }
S7::method(summary, AdjustedRisk) <- function(object, ...) { cat(.ar_lines(object, TRUE), sep = "\n"); invisible(object) }

S7::method(as.data.frame, AdjustedRisk) <- function(x, row.names = NULL, optional = FALSE, what = c("risk", "contrast", "curve", "balance", "weights"), ...) {
  what <- match.arg(what)
  if (what %in% c("balance", "weights") && is.null(x@ps))
    stop("no treatment model: use method = \"ipw\", \"both\", \"aiptw\" or \"all\"", call. = FALSE)
  switch(what, risk = x@risk, contrast = x@contrast, curve = x@curve,
         balance = x@ps$smd, weights = {
           P <- as.data.frame(x@ps$propensity); names(P) <- paste0("ps_", x@levels)
           cbind(data.frame(row = x@ps$rows, level = x@levels[x@ps$arm]), P, weight = x@ps$weight)
         })
}

.weights_generic <- S7::new_external_generic("stats", "weights", "object")
# the weights of the treatment model, one per row of the data (NA: a row that the model did not use), for the weights argument of a model
S7::method(.weights_generic, AdjustedRisk) <- function(object, ...) {
  if (is.null(object@ps)) stop("no treatment model, so no weights: use method = \"ipw\", \"both\", \"aiptw\" or \"all\"", call. = FALSE)
  w <- rep(NA_real_, object@ps$nrow)
  w[object@ps$rows] <- object@ps$weight
  w
}

S7::method(plot, AdjustedRisk) <- function(x, method = NULL, col = NULL, lty = NULL, lwd = 2, interval = TRUE, reference = TRUE, legend = TRUE,
                                           which = c("risk", "propensity", "balance"),
                                           title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  which <- match.arg(which)
  if (which != "risk") {
    fig <- .rf_adjust(.ar_figure(x, which), title, subtitle, xlab, ylab, caption, c(if (isFALSE(legend)) "legend", if (isFALSE(reference) && which == "balance") "reference"))
    .rf_base(fig, col %||% .ar_two, lty, lwd * 0.8, ...)
    return(invisible(x))
  }
  ms <- .sx_shown(method, unique(x@curve$method))
  if (.ar_fixed(x)) {
    fig <- .rf_adjust(.ar_points(x, ms, interval), title, subtitle, xlab, ylab, caption, c(if (isFALSE(legend)) "legend", if (isFALSE(interval)) "interval"))
    .rf_base(fig, col %||% .okabe_ito, lty, lwd * 0.8, ...)
    return(invisible(x))
  }
  col <- col %||% c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442", "#999999", "#882255")
  col <- rep_len(col, length(x@levels)); lty <- .sx_lty(length(x@levels), lty, ncol = 10L)
  leg <- if (isTRUE(legend)) paste0(x@treatment, " = ", x@levels) else NULL
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Adjusted ", if (x@kind == "single") "risk" else paste0("cumulative incidence of cause ", x@cause),
                                                      " by ", x@treatment, .ar_in(x), if (interval) ", pointwise intervals" else ""),
                          xlab = "Time", ylab = if (x@kind == "single") "Adjusted risk" else paste0("Adjusted cumulative incidence, cause ", x@cause)),
                     title, subtitle, xlab, ylab, caption)
  op <- graphics::par(mfrow = c(1L, length(ms)), mar = c(4, 4.2, 2.6, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb, leg)
  shown <- x@curve[x@curve$method %in% ms, , drop = FALSE]
  yl <- c(0, max(c(shown$risk, if (interval) shown$upper), na.rm = TRUE))           # one scale, so that the methods can be compared
  for (m in ms) {
    cv <- x@curve[x@curve$method == m, , drop = FALSE]
    .sx_canvas(list(...), NA, xlim = c(0, max(cv$time)), ylim = yl, xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab)
    for (i in seq_along(x@levels)) {
      d <- cv[cv$level == x@levels[i], , drop = FALSE]
      tt <- c(0, d$time); rr <- c(0, d$risk)
      if (interval && all(is.finite(d$lower))) graphics::polygon(c(tt, rev(tt)), c(0, d$lower, rev(c(0, d$upper))),
                                                                 col = grDevices::adjustcolor(col[i], 0.15), border = NA)
      graphics::lines(tt, rr, lwd = lwd, col = col[i], lty = lty[i])
    }
    if (reference) graphics::abline(v = x@times, lty = 3, col = "grey70")
    # short panel titles: the long names of the methods run into each other in panels side by side
    graphics::title(.ar_short(m, x@estimand), cex.main = 0.9, font.main = 1)
  }
  .sx_outer_close(lb, leg, 0.8, col = col, lwd = lwd, lty = lty)
  invisible(x)
}

# the target population in the subtitle of a figure
.ar_in <- function(x) switch(x@estimand, ATE = "", ATT = , ATC = paste0(" in the subjects with ", x@treatment, " = ", x@focal), paste0(" in the ", x@estimand, " population"))
.ar_two <- c("#0072B2", "#D55E00")

# a model of chosen times has no curve: the standardised risks at its times, with their intervals, one group of points per time
.ar_fixed <- function(x) S7::S7_inherits(x@fit, BinRegFit) || S7::S7_inherits(x@fit, BinRegJointFit)
.ar_points <- function(x, ms, interval) {
  r <- x@risk[x@risk$method %in% ms, , drop = FALSE]
  K <- length(x@levels); keys <- paste0(x@treatment, " = ", x@levels)
  pn <- if (length(ms) > 1L) vapply(ms, .ar_short, "", x@estimand) else ""
  i <- match(r$level, x@levels)
  # the groups of one time side by side, at most a tenth of the distance between two times apart
  side <- .sx_ew("mul", .sx_ew("sub", i, .sx_ew("div", K + 1L, 2)), 0.1)
  d <- data.frame(x = .sx_ew("add", match(r$time, x@times), side), y = r$risk, lo = r$lower, hi = r$upper, group = keys[i], panel = unname(pn[match(r$method, ms)]))
  if (length(ms) == 1L) d$panel <- ""
  fig <- .fig(c(if (any(is.finite(d$lo))) list(.fl("vbar", d, "interval", size = 1.2)), list(.fl("point", d[, c("x", "y", "group", "panel")], size = 1.6))), NULL,
              paste0("Adjusted cumulative incidence of cause ", x@cause, " by ", x@treatment, .ar_in(x),
                     if (interval && any(is.finite(d$lo))) paste0(", ", .pct(x@level), " intervals"), if (length(ms) == 1L) paste0("; ", .ar_short(ms, x@estimand))),
              "Time", paste0("Adjusted cumulative incidence, cause ", x@cause), groups = keys, panels = unname(pn),
              xat = list(at = seq_along(x@times), labels = vapply(x@times, format, "")), common = TRUE)
  fig$xlim <- c(0.5, .sx_ew("add", length(x@times), 0.5))
  fig$ylim <- c(0, .sx_ew("mul", .sx_reduce("max", c(d$y, if (interval) d$hi[is.finite(d$hi)])), 1.03)); fig$row <- TRUE
  fig
}

# figures of the treatment model, drawn by both engines from one description (.fig()). propensity: mirrored histogram of the propensity scores before and
# after weighting (Li & Greene 2013, sec. 7, Figure 2). balance: absolute standardised mean differences before and after weighting (Austin & Stuart 2015).
.ar_figure <- function(x, which) {
  if (is.null(x@ps)) stop("which = \"", which, "\" shows the treatment model, and this result has none: use method = \"ipw\", \"both\", \"aiptw\" or \"all\"", call. = FALSE)
  K <- length(x@levels); shown <- if (K == 2L) 2L else seq_len(K)
  weights <- c(ATE = "inverse probability weights", ATT = "ATT weights", ATC = "ATC weights", overlap = "overlap weights", matching = "matching weights")[[x@estimand]]
  pn <- if (K == 2L) "" else paste0(x@treatment, " = ", x@levels[shown])
  if (which == "balance") {
    s <- x@ps$smd
    if (is.null(s)) stop("the treatment model has no covariates, so there is no balance to show", call. = FALSE)
    s$before <- .sx_ew("abs", s$before); s$after <- .sx_ew("abs", s$after)
    top <- vapply(split(s$before, factor(s$covariate, unique(s$covariate))), function(v) if (all(is.na(v))) -1 else .sx_reduce("max", v, TRUE), numeric(1))
    ord <- names(top)[order(-top)]
    cut <- length(ord) > 30L
    ord <- utils::head(ord, 30L)
    s <- s[s$covariate %in% ord, , drop = FALSE]
    y <- length(ord) + 1L - match(s$covariate, ord)
    keys <- c("before weighting", "after weighting")
    pn <- if (K == 2L) "" else paste0(x@levels[-1L], " vs ", x@levels[1L])
    d <- data.frame(x = c(s$before, s$after), y = c(y, y), group = rep(keys, each = nrow(s)), panel = if (K == 2L) "" else paste0(c(s$level, s$level), " vs ", x@levels[1L]))
    d <- d[!is.na(d$x), , drop = FALSE]
    fig <- .fig(list(.fl("vline", data.frame(x = rep(0.1, length(pn)), panel = pn), "reference", colour = "grey50", lty = 2), .fl("point", d, size = 1.3)),
                NULL, paste0("Balance of the covariates before and after weighting (", weights, ")"), "absolute standardised mean difference", "",
                paste0("Dashed line: 0.1, below which a covariate is usually taken as balanced.", if (cut) " The 30 covariates with the largest differences are shown." else ""),
                groups = keys, panels = pn, yat = list(at = rev(seq_along(ord)), labels = if (length(ord) > 12L) ifelse(nchar(ord) > 28L, paste0(substr(ord, 1L, 14L), "...", substr(ord, nchar(ord) - 10L, nchar(ord))), ord) else ord,
                           cex = if (length(ord) > 12L) 0.6 else 0.8), common = TRUE)
    far <- .sx_reduce("max", c(d$x, 0.1))
    fig$xlim <- .sx_ew("mul", far, c(-0.05, 1.05)); fig$ylim <- .sx_ew("add", c(0L, length(ord)), 0.5)
    at <- pretty(c(0, far), if (length(pn) > 1L) 3L else 5L); at <- at[at <= far]
    fig$xat <- list(at = at, labels = format(at)); fig$row <- TRUE
    return(fig)
  }
  nb <- 20L
  edge <- .sx_seq(0, 1, nb + 1L)
  keys <- if (K == 2L) paste0(x@treatment, " = ", x@levels[2:1]) else c("subjects with the treatment of the panel", "subjects with another treatment")
  cw <- .ar_info(x@fit, x@cause)$cw
  w <- if (is.null(cw)) x@ps$weight else .sx_ew("mul", x@ps$weight, cw)
  hist <- function(e, own, w) {
    r <- .C(SX_group_histogram, length(e), as.double(e), as.integer(own), 2L, as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w), 0, 1, nb,
            count = double(2L * nb), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "histogram of the propensity scores")
    list(r$count[seq_len(nb)], .sx_ew("neg", r$count[nb + seq_len(nb)]))
  }
  sides <- lapply(seq_along(shown), function(q) {
    k <- shown[q]; e <- x@ps$propensity[, k]; own <- as.integer(x@ps$arm != k)
    lapply(list(hist(e, own, cw), hist(e, own, w)), function(h) .sx_rbind(lapply(1:2, function(i) data.frame(x = c(0, rep(edge, each = 2L)[-c(1L, 2L * nb + 2L)], 1), y = c(0, rep(h[[i]], each = 2L), 0),
                                                                                                         group = keys[i], panel = pn[q]))))
  })
  outline <- .sx_rbind(lapply(sides, `[[`, 1L)); filled <- .sx_rbind(lapply(sides, `[[`, 2L))
  filled$lo <- .sx_ew("pmin", filled$y, 0); filled$hi <- .sx_ew("pmax", filled$y, 0)
  at <- pretty(c(outline$y, filled$y))
  fig <- .fig(list(.fl("ribbon", filled, "weighted", alpha = 0.45), .fl("line", outline, "unweighted", size = 0.8), .fl("hline", data.frame(y = rep(0, length(pn)), panel = pn), colour = "grey30")),
              NULL, paste0("Propensity scores by treatment, before and after weighting (", weights, ")"),
              if (K == 2L) paste0("estimated probability of ", x@treatment, " = ", x@levels[2L]) else "estimated probability of the treatment of the panel",
              if (is.null(cw)) "subjects" else "subjects (sum of the case weights)",
              paste("Lines: subjects before weighting. Filled: sums of the weights.", if (K == 2L && x@estimand != "ATE")
                "The filled shapes above and below zero mirror each other when the weights balance the groups."
                else "When the weights balance the groups, the filled shapes above and below zero have the same form (their heights may differ)."),
              groups = keys, panels = pn, yat = list(at = at, labels = format(.sx_ew("abs", at), trim = TRUE)), common = TRUE)
  fig$yat_title <- TRUE
  far <- .rf_range(at)
  fig$xlim <- c(-0.03, 1.03); fig$ylim <- .sx_ew("add", far, .sx_ew("mul", .sx_ew("sub", far[2L], far[1L]), c(-0.03, 0.03)))
  fig$xat <- if (K == 2L) list(at = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "0.25", "0.5", "0.75", "1")) else list(at = c(0, 0.5, 1), labels = c("0", "0.5", "1"))
  fig$row <- TRUE
  fig
}

# report(): see zzz-methods.R (the generic is defined in scan.R, which is collated later)
