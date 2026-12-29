#' Fine-Gray regression for the cumulative incidence of a competing risk
#'
#' @description
#' Fits the proportional subdistribution hazards model of Fine and Gray (1999): the effect of
#' covariates on the \emph{cumulative incidence} of one cause (the probability of having that event
#' by time \eqn{t} when other events compete with it). Inverse-probability-of-censoring weights, the
#' robust variance of Fine and Gray, and delayed entry (Geskus 2011) are supported.
#'
#' \strong{Use it when} there are several event types (status 0 = censored, 1, 2, ... = causes) and
#' the question is how covariates change the \emph{risk} (absolute probability) of one cause, for
#' prognosis or prediction.
#' \strong{Use something else when}
#' \itemize{
#'   \item the question is about the mechanism, the rate at which the cause occurs among those still
#'     event-free: \code{\link{csc}} (cause-specific hazards). Reporting both is recommended
#'     (Latouche et al. 2013);
#'   \item a parametric cumulative incidence is wanted, a proportional odds link, or estimates for
#'     all causes jointly: \code{\link{directcif}};
#'   \item there is only one event type: \code{\link{cox}};
#'   \item no covariates, only groups: \code{\link{aj}} and \code{\link{gray_test}}.
#' }
#' @param formula a formula with \code{\link{Event}()} on the left and the covariates on the right:
#'   \tabular{ll}{
#'   \code{Event(time, status)} \tab one row per subject, right-censored \cr
#'   \code{Event(time, status, entry = entry)} \tab delayed entry (left truncation) \cr
#'   }
#'   \code{status} is 0 for censored and 1, 2, ... for the event types (a factor with the first
#'   level meaning censored also works, see \code{\link{Event}}). Covariates as in
#'   \code{\link[stats]{lm}}: numeric, factors, interactions, transformations, splines.
#'   \code{strata(g)} stratifies the baseline subdistribution hazard (and, unless \code{censoring_strata}
#'   is given, the estimation of the censoring distribution); \code{cluster(id)} groups subjects for the
#'   robust variance; \code{offset(v)} adds a known term to the linear predictor and may stand alone (\code{~ offset(v)}: only the
#'   baseline is estimated). See the section
#'   \sQuote{Weights, strata, clusters, offset and censoring groups}.
#' @param data a data frame with the variables of the formula. Rows with missing values in any of
#'   them are removed.
#' @param cause the event type of interest (default 1). All other non-zero codes are competing
#'   events.
#' @param variance the standard errors. Default: \code{"robust"} without delayed entry and
#'   \code{"analytic"} with delayed entry. \code{"robust"}: the sandwich variance of Fine and Gray (1999,
#'   Section 4), which accounts for the estimated censoring weights; with delayed entry it treats the
#'   weights as known. \code{"bootstrap"}: the variance of the estimates over \code{B} bootstrap samples
#'   of the subjects; the most accurate choice with delayed entry in small samples (n below about
#'   300; see Validation), at the cost of \code{B} refits. \code{"analytic"}: the exact infinitesimal jackknife of the
#'   case weights (Zhang, Zhang and Fine 2011; Bellach et al. 2020), which includes the estimation of the
#'   censoring, entry and all-cause distributions; with delayed entry it replaces the bootstrap at the cost of
#'   about one further iteration of the fit; without delayed entry it equals \code{"robust"}. \code{"model"}: the
#'   inverse information of the weighted partial likelihood, kept for comparison; not valid for inference
#'   in general. The robust and model-based variances are always stored in the fit.
#' @param max_iter maximum number of Newton-Raphson iterations (default 50).
#' @param tol convergence tolerance on the relative change of the log pseudo-likelihood (one number in (0, 1)).
#' @param weights non-negative case weights, one per row of \code{data} (default none). They enter the
#'   estimates of the censoring and entry distributions as well as the score, so that integer weights are
#'   the same as repeated rows; a zero weight is the same as removing the row.
#' @param censoring_strata a one-sided formula, for example \code{~ site} or \code{~ strata(site, sex)},
#'   that defines the groups in which the censoring distribution (and, with delayed entry, the entry
#'   distribution) are estimated. Default: the model \code{strata()} (or one pooled group). After the last observation of a
#'   group its censoring distribution is unknown, and its subjects with a competing event leave the risk set, also with \code{censoring}
#'   (as in \code{cmprsk::crr(cengroup = )}).
#' @param censoring a one-sided formula, for example \code{~ age + sex}, giving the covariates of a Cox
#'   regression model for the \emph{censoring time} (default \code{NULL}: the Kaplan-Meier estimate of the censoring
#'   distribution, which assumes censoring does not depend on covariates). Use it when who is censored early depends on
#'   covariates (for example sicker or older patients drop out sooner): the Kaplan-Meier weights are then biased and
#'   so are the coefficients (see Validation). The model has a Breslow baseline in each censoring group
#'   (\code{censoring_strata}, default the model \code{strata()}) and one coefficient per covariate, the same in every
#'   group; the case \code{weights} are used. The variance (\code{"robust"}, \code{"analytic"}) includes the estimation of
#'   the censoring model. With delayed entry the censoring model is fitted with the entry times (risk set
#'   \eqn{\{\mathrm{entry} < s \le \mathrm{time}\}}); this is not yet available together with model strata or
#'   \code{censoring_strata}. Factors: the first level is the reference.
#' @param truncation a one-sided formula, for example \code{~ age + sex}, used only with delayed entry and together with
#'   \code{censoring}: the covariates of a Cox model in reversed time for the \emph{entry time}, so that the distribution of
#'   the entry time may depend on covariates. Every subject then receives the case weight \eqn{1/\hat H(Y_i \mid z_i)}
#'   (Vakulenko-Lagun et al. 2022; Wang, Ying and Xu 2024); \code{print} reports the distribution of these weights and warns when some
#'   are large. Default \code{NULL} with \code{censoring}: the entry time does not depend on covariates (marginal entry distribution).
#' @param entry_weights \code{"zhang"} (default) or \code{"geskus"}: the weights of subjects with a competing
#'   event under delayed entry (Zhang, Zhang and Fine 2011; Geskus 2011). They are equal without tied
#'   times; with ties the coefficients differ slightly. Ignored without delayed entry.
#' @param B \code{variance = "bootstrap"}: number of bootstrap samples (default 200; 500 or more for
#'   final results).
#' @param seed \code{variance = "bootstrap"}: seed of the resampling: a whole number, or
#'   \code{NULL} (default) to take the seed from the random numbers of the session (so that
#'   \code{set.seed()} before the call governs the result). With \code{rng = "R"} and a number the
#'   state of the session's generator is left as it was; with \code{rng = "core"} a whole number is
#'   required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @details
#' \subsection{The model}{
#' The subdistribution hazard of cause 1 is \eqn{\lambda_1(t) = -d \log\{1 - F_1(t)\} / dt}, with
#' \eqn{F_1(t) = P(T \le t, \mathrm{cause} = 1)} the cumulative incidence. The model is
#' \deqn{\lambda_1(t \mid x) = \lambda_{10}(t) \exp(\beta^\top x), \qquad
#'       F_1(t \mid x) = 1 - \exp\{-\Lambda_{10}(t) e^{\beta^\top x}\}.}
#' Subjects who have a competing event stay in the risk set after their event, with a weight that
#' decreases as the probability of still being under observation decreases.
#' }
#' \subsection{Estimation}{
#' Without delayed entry: the weighted partial likelihood of Fine and Gray (1999) with weights
#' \eqn{\hat G(t-)/\hat G(T_i-)}, where \eqn{\hat G} is the Kaplan-Meier estimate of the censoring
#' distribution; Breslow handling of tied event times. The computation uses a forward-backward scan
#' in linear time (as proposed by Kawaguchi et al. 2021), which is why \code{fg()} is fast on large
#' data. The robust variance is the sandwich of Fine and Gray (1999), with the term for the estimated
#' censoring distribution; ties between censoring and event times follow \code{cmprsk::crr}.
#'
#' With delayed entry: the weights of Geskus (2011),
#' \eqn{\hat G(t-)\hat H(t-)/\{\hat G(T_i-)\hat H(T_i-)\}}, with \eqn{\hat G} the product-limit
#' estimate of the censoring distribution among subjects under observation and \eqn{\hat H} the
#' reverse-time product-limit estimate of the entry distribution. The model is then a weighted Cox
#' model on (start, stop] rows cut where the weights change, and the robust variance is the sandwich
#' over subjects (Lin and Wei 1989) with the weights taken as known, as in
#' \code{survival::finegray} followed by \code{coxph(..., cluster = id)}.
#' }
#' @section Standard errors with delayed entry:
#' With delayed entry the default is \code{variance = "analytic"}: the exact infinitesimal jackknife of the case weights
#' (Zhang, Zhang and Fine 2011; Bellach et al. 2020), which includes the estimation of the censoring, entry and all-cause
#' distributions. \code{"robust"} treats the weights as known and is too small. In the Monte Carlo study of the package
#' (1000 replications per setting, n = 200 and 500, light and heavy truncation, with and without ties) the ratio of the mean
#' standard error to the empirical standard deviation was 0.88 to 1.03 for \code{"robust"}, 0.90 to 1.03 for \code{"analytic"}
#' and 0.95 to 1.04 for \code{"bootstrap"}; the analytic variance was never worse than the robust one but removes only part of the
#' small-sample shortfall (n = 200: 0.90 to 0.95 against 0.88 to 0.94), so for n below about 300 the bootstrap of the subjects
#' (\code{variance = "bootstrap"}; Efron and Tibshirani 1993), which re-estimates the weights in every sample, is the most
#' accurate, at the cost of \code{B} refits. Coverage of 95\% intervals was 92 to 96\% (all three).
#' @section Interpreting the coefficients:
#' \itemize{
#'   \item The printed effect is the \strong{subdistribution hazard ratio} (sHR, \eqn{e^\beta}). Its
#'     direction is directly interpretable: \strong{sHR > 1 means a higher cumulative incidence of
#'     the cause at every time point}, sHR < 1 a lower one, for a one-unit increase of a numeric
#'     covariate or a factor level against the reference, other covariates fixed.
#'   \item Its \emph{size} is not a ratio of risks, and it is not the effect on the rate of the
#'     event among those still event-free (that is the cause-specific HR of \code{\link{csc}}). An
#'     sHR of 1.5 does not mean a 50\% higher risk. Report absolute risks next to it:
#'     \code{predict(fit, newdata, times)} gives \eqn{F_1(t \mid x)} (Austin and Fine 2017).
#'   \item A covariate can raise the cumulative incidence of cause 1 without any effect on its
#'     cause-specific hazard, only by lowering the hazard of the competing cause (subjects then live
#'     longer and have more time to experience cause 1). Fitting \code{\link{csc}} as well shows
#'     which mechanism is at work.
#'   \item Units, interactions and factors are read as in \code{\link{cox}}: the sHR for \eqn{k}
#'     units is \eqn{sHR^k}; with \code{a * b} the effect of \code{a} applies at \code{b = 0}.
#' }
#' A sentence for a report: \emph{"In a Fine-Gray model, treatment was associated with a lower
#' cumulative incidence of relapse (sHR 0.72, 95\% CI 0.58 to 0.90); the predicted 5-year
#' incidence was 24\% with and 31\% without treatment for a 60-year-old patient."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Proportional subdistribution hazards}{the sHR is constant over time. Test it with
#'     \code{\link{ph_test}(fit)} (score test of Zhou, Fine and Laird 2013, with a residual plot; with delayed
#'     entry, case weights, strata, clusters, offset, censoring groups or censoring models the same test is
#'     extended to the estimating equation of the fit, decision of 2026-12-03, ADR-025) or with
#'     \code{\link{time_effects}(fit)}. Compare \code{plot(fit, newdata)} with the non-parametric \code{\link{aj}} curves of the same groups,
#'     or fit the model on early and late follow-up separately (\code{\link{cif_plot}} with
#'     \code{type = "unadjusted"} overlays them).}
#'   \item{Censoring independent of the event and of the covariates}{the Kaplan-Meier weights assume
#'     censoring does not depend on the covariates. When it does strongly, results can be biased.}
#'   \item{Coherence across causes}{Fine-Gray models fitted separately for each cause need not give
#'     cumulative incidences that sum to at most 1. When predictions for all causes are needed
#'     together, \code{\link{directcif}} (\code{estimation = "joint"}) models them jointly.}
#' }
#' @section Weights, strata, clusters, offset and censoring groups:
#' Without delayed entry and without any of these, \code{fg()} uses the fast forward-backward scan and the
#' robust variance of Fine and Gray (1999) that includes the estimation of the censoring distribution.
#' With delayed entry, \code{weights}, \code{strata()}, \code{cluster()}, \code{offset()} or
#' \code{censoring_strata} the model is fitted by the unified estimator: a weighted Cox model
#' (subjects with a competing event stay in the risk set with weights from the censoring distribution \eqn{G},
#' the entry distribution \eqn{H} and, for \code{"zhang"}, the all-cause survival, each estimated within
#' its censoring group and with the case weights), stratified by the model
#' strata, with the offset added to the linear predictor. The data are not expanded: the weights are products of a function of time and of
#' the subject, and the sums over the risk sets are running sums, so that the cost grows with \eqn{n \log n}, with delayed entry too.
#' Without delayed entry the robust variance is the Fine-Gray sandwich with the correction for the
#' estimated censoring distribution of each group, summed over clusters (checked against the numerical infinitesimal
#' jackknife of the case weights in the tests). With delayed entry \code{variance = "robust"} is the sandwich of Lin and
#' Wei (1989) summed over clusters (subjects when there is no \code{cluster()}), \emph{treating the estimated
#' weights as known}; it can be too small, so the default there is \code{"analytic"}, with \code{"bootstrap"} for small samples (the
#' bootstrap resamples whole clusters). The baseline of \code{predict()} is the one of x = 0 and offset 0 in
#' each stratum; the variables of the offset (and of the strata) must be in \code{newdata}. Weights, strata,
#' clusters and the censoring groups are extensions of the published methods, checked against
#' \code{survival::finegray} + \code{coxph} and against the identities in the tests.
#'
#' With \code{censoring = ~ ...} the weight of a subject with a competing event at time \eqn{X_i} is
#' \eqn{G_i(t-) / G_i(X_i-)} at each later event time \eqn{t}, with \eqn{G_i(t) = \exp\{-e^{z_i\gamma}\Lambda(t)\}} from the Cox model for
#' the censoring time. These weights are not a product of a function of \eqn{t} and of \eqn{i}, so the estimator
#' takes longer than the scan. Subjects with a competing event who have the same censoring covariates are taken together: with a categorical covariate
#' a fit takes about 0.06 s at \eqn{n = 32000}, with a continuous covariate about 0.4 s, and there the time grows with the number of different
#' values times the number of event times. The standard errors include the estimation of
#' the censoring coefficients and baseline (an exact first-order expansion; extension of Fine and Gray 1999,
#' checked against the numerical infinitesimal jackknife of the case weights in the tests, max difference
#' below \eqn{10^{-9}}). \code{\link{time_effects}} takes such a model and keeps the censoring model in its refits
#' (Monte Carlo in \code{validation/te_fg_cens/}).
#' @section Shared frailty for clustered data:
#' \code{fg(Event(time, status) ~ x + frailty(id), data)} gives every cluster (hospital, family) a gamma
#' frailty \eqn{z_c} with mean 1 and variance \eqn{\theta} that multiplies the subdistribution hazard of
#' all its members, \eqn{\lambda_k(t \mid z_c) = z_c \lambda_{0}(t) \exp(x'\beta)}. Katsahian et al. (2006, eqs. 3, 6
#' and 7) proposed this weighted risk set with a normal random effect on the log subdistribution hazard; the gamma
#' frailty and its marginal likelihood (Klein 1992) on that risk set are an extension, validated numerically. The
#' Fine-Gray rows (subjects with a competing event stay in the risk set with the weight \eqn{G(t)/G(T)}) are
#' fitted by the marginal likelihood with the Breslow baseline profiled out by the EM fixed point; the result
#' is a \code{FrailtyFit} (see \code{\link{frailty}}), whose \code{predict()} gives the cumulative incidence:
#' for a new cluster (\code{frailty = "marginal"}), for the average cluster (\code{"conditional"}) or for an
#' observed cluster (\code{"cluster"}). \strong{Use it} to estimate the effects within clusters and the
#' heterogeneity between them; \strong{use \code{cluster(id)} instead} for the population-average
#' effect with a robust variance. With \code{strata()} every stratum has its own baseline subdistribution hazard and
#' the strata share one frailty distribution. \code{offset()}, \code{censoring_strata}, \code{censoring}
#' and case \code{weights} work as in \code{fg()} without frailty (the weighted rows of the core; a
#' whole-number weight is the number of repetitions of the subject inside its cluster, and a weight that is not a
#' whole number is an extension through the gamma function). The standard errors come from the profile
#' pseudo-likelihood and treat the censoring weights as known (\code{variance = "model"}, the default), or from
#' \code{variance = "bootstrap"}: the clusters are resampled with replacement and the whole fit, weights
#' included, is repeated (\code{B}, \code{seed}). \code{cluster()} is refused with a message
#' (a robust variance around a model that already has a cluster term is not available; use the bootstrap).
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{the Cox model for the censoring time cannot be estimated}}{the data have too few censored subjects for
#'     the covariates of \code{censoring}, or a covariate separates them: use fewer covariates. Without any censored
#'     subject the weights are 1 and no model is fitted.}
#'   \item{\code{WARNING: the fit did NOT converge}}{usually a covariate with no events of the cause
#'     in one of its levels (separation) or collinear covariates.}
#'   \item{\code{a linear combination of the other covariates and strata}}{a covariate that is constant within
#'     the strata (or equal to a stratum indicator) has no effect that can be estimated next to the baseline hazard of every
#'     stratum; the whole model is refused. Remove the covariate, or the \code{strata()} term.}
#'   \item{\code{no events of the requested type}}{\code{cause} does not occur in the data; check the
#'     codes with \code{table(status)}.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
#'     \code{BIC} (pseudo-likelihood: for description only, \code{anova} stops), \code{nobs}, \code{predict}
#'     (\code{\link{predict.SurvX}}), \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot}
#'     (= \code{\link{cif_plot}}), \code{formula}, \code{model.matrix}, \code{update}.}
#'   \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}}; a warning is given when several Fine-Gray models
#'     predict cumulative incidences that sum to more than one.}
#'   \item{Checks of the model}{\code{\link{ph_test}} (test of proportional subdistribution hazards, every fit
#'     without \code{frailty()}), \code{\link{time_effects}} (time-varying subdistribution effects, every fit).}
#'   \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}} (g-formula, IPW and AIPTW).}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}},
#'     \code{\link{model_scan}}.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{with \code{frailty()} several functions are refused, \code{\link{ph_test}}
#'     among them; see the section on the shared frailty.}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}; 82 simulated and real data sets, up to \eqn{n = 20000}): against
#' \code{cmprsk::crr} 2.2, coefficients to \eqn{10^{-7}}, the robust variance to \eqn{10^{-9}}
#' (including heavily tied data) and predicted cumulative incidences (\code{predict.crr}) to
#' \eqn{2 \times 10^{-8}}; with delayed entry, against \code{survival::finegray} + \code{coxph}, robust
#' variances to \eqn{2 \times 10^{-7}} and coefficients to \eqn{2 \times 10^{-5}}, where the remaining
#' difference comes from \code{coxph} stopping before the maximum (its log-likelihood is higher at the
#' \code{fg()} estimate). In a Monte Carlo study (1000 replications, \eqn{n} = 200, 500, 1000) the
#' robust standard errors without delayed entry matched the empirical standard deviation (ratio 0.96
#' to 1.02, coverage 94.0 to 95.6\%). With delayed entry they were 5 to 11\% too small (coverage 91
#' to 95\%), because the weights are treated as known, as in \pkg{survival}; with small samples and
#' heavy truncation, interpret the intervals with this in mind. When censoring depends on a covariate (Monte Carlo, 1000 replications,
#' \eqn{n = 400}, censoring rate \eqn{0.4 e^{0.8 x}}, true coefficient 0.5) the Kaplan-Meier weights gave a mean estimate of 0.427
#' (coverage 87.5\%) and \code{censoring = ~ x} gave 0.492 (standard error / empirical SD 1.03, coverage 95.8\%); when censoring does not depend on
#' the covariate both gave 0.507. On \eqn{n = 10000}, \code{fg()} takes
#' about 0.01 s and \code{crr} about 150 s.
#' @return
#' An S7 object of class \code{FineGrayFit}. Main slots: \code{coefficients}, \code{vcov} (robust, bootstrap
#' or model, as requested), \code{vcov_robust}, \code{vcov_model}, \code{vcov_boot}, \code{loglik} (log
#' pseudo-likelihood), \code{loglik_null}, \code{cause}, \code{n}, \code{nevent}, \code{converged}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)}, \code{summary(fit)} \tab sHRs with intervals and p-values and the
#'     \code{Reading:} lines \cr
#'   \code{\link{estimates}(fit)} \tab the table as a data frame \cr
#'   \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{nobs} \tab extractors \cr
#'   \code{predict(fit, newdata, times)} \tab cumulative incidence of the cause, one row per row of
#'     \code{newdata}, one column per time; with \code{se = TRUE} a list of \code{cif}, \code{se},
#'     \code{lower} and \code{upper} (complementary log-log limits at \code{level}, from the
#'     infinitesimal jackknife of the coefficients and of the baseline hazard, the estimation of the
#'     weights included; Zhang, Zhang and Fine 2011); \code{threads} shares this work without
#'     changing the result \cr
#'   \code{\link{cif_coherent}} \tab makes the incidences of several causes add up to at most one \cr
#'   \code{plot(fit, ...)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative
#'     incidence curves, with bootstrap intervals and adjusted (marginal) curves \cr
#'   \code{\link{brier_score}}, \code{\link{auc_t}}, \code{\link{compare_models}} \tab predictive
#'     performance \cr
#' }
#' @references
#' \emph{Model, weights and robust variance:}
#' Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing
#'   risk. Journal of the American Statistical Association 94:496-509.
#'
#' \emph{Sandwich variance in general:}
#' White H (1982). Maximum likelihood estimation of misspecified models. Econometrica 50:1-25.
#'
#' \emph{Delayed entry:}
#' Geskus RB (2011). Cause-specific cumulative incidence estimation and the Fine and Gray model under
#'   both left truncation and right censoring. Biometrics 67:39-49.
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
#'   the American Statistical Association 84:1074-1078.
#'
#' \emph{Bootstrap variance:}
#' Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall, New York.
#'
#' \emph{Computation:}
#' Kawaguchi ES, Shen JI, Suchard MA, Li G (2021). Scalable algorithms for large competing risks
#'   data. Journal of Computational and Graphical Statistics 30:685-693.
#'
#' \emph{Interpretation and reporting:}
#' Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should
#'   report results on all cause-specific hazards and cumulative incidence functions. Journal of
#'   Clinical Epidemiology 66:648-653.
#' Austin PC, Fine JP (2017). Practical recommendations for reporting Fine-Gray model analyses for
#'   competing risk data. Statistics in Medicine 36:4391-4400.
#'
#' The references of a particular fit: \code{sx_references(fit)}; all references behind
#' \code{fg()}: \code{sx_references("fg")}.
#' @seealso
#' \code{\link{csc}} (cause-specific hazards), \code{\link{directcif}} (parametric cumulative
#' incidence), \code{\link{aj}} and \code{\link{gray_test}} (non-parametric), \code{\link{cif_plot}},
#' \code{\link{predict.SurvX}}, \code{\link{Event}}.
#' @examples
#' set.seed(1)
#' n <- 400
#' d <- data.frame(treat = factor(rbinom(n, 1, 0.5), labels = c("control", "new")),
#'                 age = round(rnorm(n, 60, 10)))
#' t1 <- rexp(n, 0.10 * exp(-0.4 * (d$treat == "new") + 0.02 * (d$age - 60)))   # relapse
#' t2 <- rexp(n, 0.05 * exp(0.04 * (d$age - 60)))                               # death without relapse
#' cens <- runif(n, 0, 12)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))   # 0 censored, 1 relapse, 2 death
#' table(d$status)
#'
#' ## 1. subdistribution hazard ratios for relapse
#' fit <- fg(Event(time, status) ~ treat + I(age / 10), d, cause = 1)
#' fit
#'
#' ## 2. absolute risks: cumulative incidence of relapse at 2 and 5 years
#' nd <- data.frame(treat = c("control", "new"), age = 60)
#' predict(fit, nd, times = c(2, 5))
#' plot(fit, newdata = nd, conf.int = FALSE)
#'
#' ## 3. the mechanism: cause-specific hazards of both causes
#' csc(Event(time, status) ~ treat + I(age / 10), d)
#'
#' ## 4. delayed entry, with bootstrap standard errors
#' d$entry <- runif(n, 0, 0.3) * d$time
#' fg(Event(time, status, entry = entry) ~ treat + I(age / 10), d, variance = "bootstrap", B = 50)
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
fg <- function(formula, data, cause = 1L, variance = c("robust", "model", "bootstrap", "analytic"), max_iter = 50L, tol = 1e-10,
               B = 200L, seed = NULL, rng = c("R", "core"), weights = NULL, censoring_strata = NULL,
               entry_weights = c("zhang", "geskus"), censoring = NULL, truncation = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); variance_given <- !missing(variance); variance <- match.arg(variance); entry_weights <- match.arg(entry_weights)
  seed <- .resolve_seed(seed, rng, need = variance == "bootstrap")
  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "fg()", specials_ok = TRUE, offset_ok = TRUE, frailty_ok = TRUE)
  n <- length(f$time); p <- ncol(f$X); cause <- as.integer(cause)
  if (p < 1L && is.null(f$offset)) stop("at least one covariate or an offset() is needed", call. = FALSE)
  if (!variance_given && !is.null(f$entry)) variance <- "analytic"      # default with delayed entry (decision of 2026-12-01)
  weights <- .fg_weights(weights, f, n)
  cg <- .fg_cens_groups(censoring_strata, if (missing(data)) NULL else data, f)
  # without delayed entry and without any modifier the forward-backward scan is used (fast, and its robust variance includes
  # the estimation of the censoring distribution); everything else goes through the unified estimator of the core (ADR-012)
  cz <- .fg_cens_covariates(censoring, if (missing(data)) NULL else data, f)
  tz <- .fg_cens_covariates(truncation, if (missing(data)) NULL else data, f, arg = "truncation", what = "covariates of the truncation model")
  if (!is.null(tz) && is.null(f$entry)) stop("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)", call. = FALSE)
  if (!is.null(tz) && is.null(cz)) stop("truncation = ~ ... needs a censoring model as well (censoring = ~ ...); the Kaplan-Meier weights assume that the entry time does not depend on covariates", call. = FALSE)
  if (!is.null(cz) && !is.null(f$entry) && (!is.null(f$strata) || !is.null(cg$codes)))
    stop("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet", call. = FALSE)
  scan <- is.null(f$entry) && is.null(weights) && is.null(f$strata) && is.null(f$cluster) && is.null(f$offset) && is.null(cg$codes) && is.null(cz)
  ew <- if (is.null(f$entry) || !is.null(cz)) NULL else entry_weights    # with a censoring model the entry law is the case weight 1/H
  if (!is.null(f$frailty)) return(.fg_frailty(cl, f, cause, weights, cg, cz, tz, entry_weights, variance, variance_given, max_iter, tol, B = B, seed = seed))
  nm <- colnames(f$X)
  common <- list(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, n = n, time = f$time, status = f$status,
                 X = f$X, cause = cause, variance = variance, entry = f$entry, weights = weights, offset = f$offset,
                 offset_terms = f$offset_terms, strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars,
                 cluster = f$cluster, cens_group = cg$codes, cens_levels = cg$levels, cens_text = cg$text, entry_weights = ew,
                 scan = scan, cens_z = if (!is.null(cz)) cz$X, cens_formula = if (!is.null(cz)) cz$text,
                 trunc_z = if (!is.null(tz)) tz$X, trunc_formula = if (!is.null(tz)) tz$text)
  if (scan) {
    r <- .C(SX_fg, as.integer(n), as.integer(p), f$time, f$status, .rm(f$X), as.integer(cause),
            as.integer(max_iter), as.double(tol), beta = double(p), var_model = double(p * p), var_robust = double(p * p),
            info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "fg")
    vm <- matrix(r$var_model, p, p, dimnames = list(nm, nm)); vr <- matrix(r$var_robust, p, p, dimnames = list(nm, nm))
    fit <- do.call(FineGrayFit, quote = TRUE, c(common, list(coefficients = stats::setNames(r$beta, nm), vcov = if (variance == "model") vm else vr,
                                                vcov_analytic = if (variance == "analytic") vr,
                                                loglik = r$info_d[2L], nevent = r$info_i[4L], iterations = r$info_i[1L],
                                                converged = as.logical(r$info_i[2L]), flags = r$info_i[3L],
                                                vcov_model = vm, vcov_robust = vr, loglik_null = r$info_d[1L])))
  } else {
    r <- .fg_fit_core(f$time, f$status, f$X, cause, f$entry, weights, f$offset, f$strata, cg$codes, f$cluster, entry_weights, max_iter, tol,
                       analytic = variance == "analytic", cens_z = if (!is.null(cz)) cz$X, trunc_z = if (!is.null(tz)) tz$X)
    fit <- do.call(FineGrayFit, quote = TRUE, c(common, list(coefficients = r$coefficients, vcov_analytic = r$vcov_analytic,
                                                cens_coefficients = r$cens_coefficients, cens_vcov = r$cens_vcov,
                                                trunc_coefficients = r$trunc_coefficients, trunc_vcov = r$trunc_vcov,
                                                trunc_weight = r$trunc_weight,
                                                vcov = if (variance == "model") r$vcov_model else if (variance == "analytic") r$vcov_analytic else r$vcov_robust,
                                                loglik = r$loglik, nevent = as.integer(sum(f$status == cause)), iterations = r$iterations,
                                                converged = r$converged, flags = r$flags, vcov_model = r$vcov_model,
                                                vcov_robust = r$vcov_robust, loglik_null = r$loglik_null)))
  }
  if (variance == "bootstrap") {
    vb <- .fg_bootstrap(f, weights, cg$codes, cause, entry_weights, scan, as.integer(B), seed, max_iter, tol, if (!is.null(cz)) cz$X, if (!is.null(tz)) tz$X)
    fit@vcov_boot <- vb
    fit@vcov <- vb
  }
  fit
}

# does an fg() fit use anything beyond (delayed entry): weights, strata, cluster, offset or censoring groups
.fg_extras <- function(fit) !isTRUE(fit@scan) && (!is.null(fit@weights) || !is.null(fit@strata) || !is.null(fit@cluster) ||
                                                    !is.null(fit@offset) || !is.null(fit@cens_group) || !is.null(fit@cens_z))

# covariates of the Cox model for the censoring time (ADR-013): censoring = ~ z1 + z2, evaluated in `data` like the model formula
# (factors: first level is the reference, one column per other level; no intercept). Layout only: the fit is in the core.
.fg_cens_covariates <- function(cs, data, f, arg = "censoring", what = "covariates of the censoring model") {
  if (is.null(cs)) return(NULL)
  if (!inherits(cs, "formula") || length(cs) != 2L)
    stop(arg, " must be a one-sided formula such as ~ age + sex", call. = FALSE)
  txt <- paste(deparse(cs[[2L]], width.cutoff = 500L), collapse = "")
  if (any(c("strata", "cluster", "offset") %in% all.names(cs[[2L]])))
    stop(arg, " (", txt, "): strata(), cluster() and offset() are not allowed; censoring groups are set by censoring_strata (or the model strata)", call. = FALSE)
  mf <- tryCatch(stats::model.frame(cs, data, na.action = stats::na.pass), error = function(e)
    stop(arg, " (", txt, "): ", conditionMessage(e), call. = FALSE))
  X <- stats::model.matrix(cs, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (!ncol(X)) stop(arg, " (", txt, ") has no covariate", call. = FALSE)
  na <- attr(f$mf, "na.action")
  if (nrow(X) != length(f$time) + length(na)) stop(arg, " (", txt, ") does not have one row per row of data", call. = FALSE)
  if (length(na)) X <- X[-na, , drop = FALSE]
  if (any(!is.finite(X))) stop(arg, " (", txt, ") has missing or non-finite values in the rows used by the model", call. = FALSE)
  .sx_check_collinear(X, what)
  list(X = X, text = txt)
}

# case weights: one value per row of the model frame, finite and not negative (zero = the row is left out)
.fg_weights <- function(weights, f, n) {
  if (is.null(weights)) return(NULL)
  omit <- attr(f$mf, "na.action")
  if (!is.null(omit) && length(weights) == n + length(omit)) weights <- weights[-omit]
  if (length(weights) != n) stop("weights must have one value per row of data", call. = FALSE)
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0))
    stop("weights must be finite and not negative", call. = FALSE)
  if (!any(weights > 0)) stop("all weights are zero", call. = FALSE)
  as.double(weights)
}

# censoring groups: the groups in which the censoring distribution G and the entry distribution H are estimated (P5 of
# docs/PLAN.md). Default: the model strata; censoring_strata = ~ expr (one expression, strata(a, b) for several variables)
# sets them apart from the model strata. Codes are 0-based; NULL = one pooled group.
.fg_cens_groups <- function(cs, data, f) {
  if (is.null(cs)) return(list(codes = f$strata, levels = f$strata_levels, text = NULL))
  if (!inherits(cs, "formula") || length(cs) != 2L)
    stop("censoring_strata must be a one-sided formula such as ~ site or ~ strata(site, sex)", call. = FALSE)
  txt <- paste(deparse(cs[[2L]], width.cutoff = 500L), collapse = "")
  x <- tryCatch(eval(cs[[2L]], data, .sx_specials_env(environment(cs))), error = function(e)
    stop("censoring_strata (", txt, "): ", conditionMessage(e), call. = FALSE))
  na <- attr(f$mf, "na.action")
  n0 <- length(f$time) + length(na)
  if (length(x) != n0) stop("censoring_strata (", txt, ") has ", length(x), " values but the data have ", n0, " rows", call. = FALSE)
  if (length(na)) x <- x[-na]
  if (anyNA(x)) stop("censoring_strata (", txt, ") has missing values in the rows used by the model", call. = FALSE)
  g <- factor(x)
  list(codes = as.integer(g) - 1L, levels = levels(g), text = txt)
}

# nonparametric bootstrap of the subjects (of the clusters when cluster() is given, P9): the variance then includes the
# estimation of the censoring (and, with delayed entry, truncation) weights
.fg_bootstrap <- function(f, weights, group, cause, entry_weights, scan, B, seed, max_iter, tol, cens_z = NULL, trunc_z = NULL) {
  if (B < 2L) stop("B must be at least 2", call. = FALSE)
  n <- length(f$time); p <- ncol(f$X); nm <- colnames(f$X)
  units <- if (is.null(f$cluster)) NULL else split(seq_len(n), factor(f$cluster, levels = unique(f$cluster)))
  draws <- .sx_resample(if (is.null(units)) n else length(units), B, seed)
  est <- matrix(NA_real_, B, p)
  for (b in seq_len(B)) {
    i <- if (is.null(units)) draws[b, ] else unlist(units[draws[b, ]], use.names = FALSE)
    est[b, ] <- tryCatch(.fg_coef(f, i, weights, group, cause, entry_weights, scan, max_iter, tol, cens_z, trunc_z), error = function(e) rep(NA_real_, p))
  }
  r <- .C(SX_cov_complete, as.integer(B), as.integer(p), .rm(est), out = double(p * p), nok = integer(1), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")                  # covariance of the samples that could be fitted
  .sx_rc(r$rc, "bootstrap variance")
  nok <- r$nok
  if (nok < max(10L, B / 2)) stop("the bootstrap failed: only ", nok, " of ", B, " samples could be fitted", call. = FALSE)
  if (nok < B) warning(B - nok, " of ", B, " bootstrap samples could not be fitted and were left out", call. = FALSE)
  structure(matrix(r$out, p, p, dimnames = list(nm, nm)), B = nok)
}

# coefficients of one Fine-Gray fit on the rows i of the model frame (NA when it does not converge)
.fg_coef <- function(f, i, weights, group, cause, entry_weights, scan, max_iter, tol, cens_z = NULL, trunc_z = NULL) {
  X <- f$X[i, , drop = FALSE]; p <- ncol(X)
  if (scan) {
    r <- .C(SX_fg, as.integer(length(i)), as.integer(p), as.double(f$time[i]), as.integer(f$status[i]), .rm(X), as.integer(cause),
            as.integer(max_iter), as.double(tol), beta = double(p), var_model = double(p * p), var_robust = double(p * p),
            info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    return(if (r$rc != 0L || !as.logical(r$info_i[2L])) rep(NA_real_, p) else r$beta)
  }
  sub <- function(v) if (is.null(v)) NULL else v[i]
  r <- .fg_fit_core(f$time[i], f$status[i], X, cause, sub(f$entry), sub(weights), sub(f$offset), sub(f$strata), sub(group), NULL,
                    entry_weights, max_iter, tol, cens_z = if (!is.null(cens_z)) cens_z[i, , drop = FALSE],
                    trunc_z = if (!is.null(trunc_z)) trunc_z[i, , drop = FALSE])
  if (isTRUE(r$converged)) unname(r$coefficients) else rep(NA_real_, p)
}

# the same for all modifiers (ADR-012, plan R4): case weights, censoring groups (0-based integer codes or NULL) and
# the entry weight kind "zhang" / "geskus"; row weights contain the case weight; ids are 1-based
.fg_expand_ext <- function(time, status, entry, cause, weights = NULL, group = NULL, entry_weights = c("zhang", "geskus"),
                           strata = NULL, cens_z = NULL, trunc_z = NULL, max_iter = 50L, tol = 1e-10) {
  entry_weights <- match.arg(entry_weights)
  n <- length(time); he <- !is.null(entry); hw <- !is.null(weights); hg <- !is.null(group); hs <- !is.null(strata)
  ng <- if (hg) max(1L, as.integer(max(group)) + 1L) else 1L
  # with cens_z (and trunc_z) the weights come from the Cox models of fg(censoring = , truncation = ) (plan R8), in the core
  pc <- if (is.null(cens_z)) 0L else ncol(cens_z); pt <- if (is.null(trunc_z)) 0L else ncol(trunc_z)
  call <- function(cap) .C(SX_fg_expand_ext, as.integer(n), as.double(time), as.integer(status), as.integer(he),
                           if (he) as.double(entry) else double(1), as.integer(cause), as.integer(hw), if (hw) as.double(weights) else double(1),
                           as.integer(hg), if (hg) as.integer(group) else integer(1), as.integer(ng), as.integer(entry_weights == "geskus"),
                           as.integer(hs), if (hs) as.integer(strata) else integer(1), as.integer(pc), if (pc) .rm(cens_z) else double(1),
                           as.integer(pt), if (pt) .rm(trunc_z) else double(1), as.integer(max_iter), as.double(tol),
                           as.integer(cap), id = integer(max(cap, 1L)), start = double(max(cap, 1L)), stop = double(max(cap, 1L)),
                           st = integer(max(cap, 1L)), w = double(max(cap, 1L)), nrow = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  r <- call(0L); .sx_rc(r$rc, "Fine-Gray weights")
  m <- r$nrow
  if (m) { r <- call(m); .sx_rc(r$rc, "Fine-Gray weights") }
  k <- seq_len(m)
  data.frame(id = r$id[k] + 1L, start = r$start[k], stop = r$stop[k], status = r$st[k], w = r$w[k])
}

# the unified Fine-Gray fit of the core (sc_fg_fit, ADR-012, plan R4): entry, weights, offset, strata (model strata, 0-based
# integer codes), group (censoring groups, 0-based codes), cluster (any vector) and the entry weight kind. Returns the
# coefficients, the model variance, the robust variance (weights treated as known) and the fit information.
.fg_fit_core <- function(time, status, X, cause = 1L, entry = NULL, weights = NULL, offset = NULL, strata = NULL, group = NULL,
                         cluster = NULL, entry_weights = c("zhang", "geskus"), max_iter = 50L, tol = 1e-10, analytic = FALSE, infl = FALSE,
                         cens_z = NULL, trunc_z = NULL) {
  entry_weights <- match.arg(entry_weights)
  n <- length(time); p <- ncol(X)
  pc <- if (is.null(cens_z)) 0L else ncol(cens_z)                    # covariates of the Cox model for the censoring time (ADR-013)
  pt <- if (is.null(trunc_z)) 0L else ncol(trunc_z)                  # covariates of the Cox model (reversed time) for the entry time
  cl <- if (is.null(cluster)) NULL else match(cluster, unique(cluster)) - 1L
  nc <- if (is.null(cl)) n else max(cl) + 1L        # rows of infl: one per cluster (per subject without cluster())
  r <- .C(SX_fg_fit, as.integer(n), as.integer(p), as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry),
          as.double(time), as.integer(status), as.integer(cause), .rm(X), as.integer(!is.null(weights)),
          if (is.null(weights)) double(1) else as.double(weights), as.integer(!is.null(offset)),
          if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(strata)),
          if (is.null(strata)) integer(1) else as.integer(strata), as.integer(!is.null(group)),
          if (is.null(group)) integer(1) else as.integer(group), as.integer(pc > 0L), as.integer(pc), if (pc) .rm(cens_z) else double(1),
          as.integer(pt), if (pt) .rm(trunc_z) else double(1),
          as.integer(entry_weights == "geskus"), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(if (is.null(cl)) 0L else max(cl) + 1L),
          as.integer(max_iter), as.double(tol), beta = double(p), var_model = double(p * p), var_robust = double(p * p),
          as.integer(analytic), var_analytic = double(p * p), as.integer(infl), infl = double(nc * p), cens_beta = double(max(pc, 1L)), cens_var = double(max(pc, 1L)^2),
          trunc_beta = double(max(pt, 1L)), trunc_var = double(max(pt, 1L)^2), trunc_weight = double(n), info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (pc && r$rc == -4L)
    stop("fg(): the Cox model for the ", if (pt) "censoring or entry" else "censoring", " time cannot be estimated (too few censored subjects ",
         "for its covariates, or separation); use fewer covariates in censoring", call. = FALSE)
  .sx_rc(r$rc, "fg")
  nm <- colnames(X)
  list(infl = if (infl) matrix(r$infl, nc, p, byrow = TRUE, dimnames = list(NULL, nm)),
       coefficients = stats::setNames(r$beta, nm), vcov_model = matrix(r$var_model, p, p, dimnames = list(nm, nm)),
       vcov_robust = matrix(r$var_robust, p, p, dimnames = list(nm, nm)),
       vcov_analytic = if (analytic) matrix(r$var_analytic, p, p, dimnames = list(nm, nm)), loglik = r$info_d[2L], loglik_null = r$info_d[1L],
       iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], nevent = r$info_i[4L],
       cens_coefficients = if (pc) stats::setNames(r$cens_beta, colnames(cens_z)),
       cens_vcov = if (pc) matrix(r$cens_var, pc, pc, dimnames = list(colnames(cens_z), colnames(cens_z))),
       trunc_coefficients = if (pt) stats::setNames(r$trunc_beta, colnames(trunc_z)),
       trunc_vcov = if (pt) matrix(r$trunc_var, pt, pt, dimnames = list(colnames(trunc_z), colnames(trunc_z))),
       trunc_weight = if (pc && !is.null(entry)) r$trunc_weight)
}

# baseline cumulative subdistribution hazard of the same fit at x = 0 and offset 0, per stratum
.fg_fit_baseline <- function(time, status, X, beta, cause = 1L, entry = NULL, weights = NULL, offset = NULL, strata = NULL,
                             group = NULL, entry_weights = c("zhang", "geskus"), cens_z = NULL, trunc_z = NULL) {
  entry_weights <- match.arg(entry_weights)
  n <- length(time); p <- ncol(X)
  pc <- if (is.null(cens_z)) 0L else ncol(cens_z)
  pt <- if (is.null(trunc_z)) 0L else ncol(trunc_z)
  r <- .C(SX_fg_fit_baseline, as.integer(n), as.integer(p), as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry),
          as.double(time), as.integer(status), as.integer(cause), .rm(X), as.integer(!is.null(weights)),
          if (is.null(weights)) double(1) else as.double(weights), as.integer(!is.null(offset)),
          if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(strata)),
          if (is.null(strata)) integer(1) else as.integer(strata), as.integer(!is.null(group)),
          if (is.null(group)) integer(1) else as.integer(group), as.integer(pc > 0L), as.integer(pc), if (pc) .rm(cens_z) else double(1),
          as.integer(pt), if (pt) .rm(trunc_z) else double(1),
          as.integer(entry_weights == "geskus"), as.double(beta),
          time = double(n), cumhaz = double(n), stratum = integer(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "baseline subdistribution hazard")
  k <- seq_len(r$m)
  data.frame(time = r$time[k], cumhaz = r$cumhaz[k], stratum = r$stratum[k])
}

# Fine-Gray data with delayed entry (Geskus 2011): subjects with a competing event stay in the risk
# set after their event time T_i with weight w_i(t) = G(t-) H(t-) / {G(T_i-) H(T_i-)}, where G is
# the product-limit estimate of the censoring distribution (risk set entry < s <= time) and H the
# reverse-time product-limit estimate of the entry distribution, H(t) = prod_{l > t} {1 - e(l)/R(l)}
# with R(l) = #{entry_j <= l < time_j}. The weights are constant between the jump points of G and H,
# so the extended rows are cut there. Without entry the weights are those of Fine & Gray (1999).
.fg_expand <- function(time, status, entry, cause) {
  n <- length(time); he <- !is.null(entry)
  call <- function(cap) .C(SX_fg_expand, as.integer(n), as.double(time), as.integer(status), as.integer(he),
                           if (he) as.double(entry) else double(1), as.integer(cause), as.integer(cap), id = integer(max(cap, 1L)),
                           start = double(max(cap, 1L)), stop = double(max(cap, 1L)), st = integer(max(cap, 1L)), w = double(max(cap, 1L)),
                           nrow = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  r <- call(0L); .sx_rc(r$rc, "Fine-Gray weights")
  m <- r$nrow
  if (m) { r <- call(m); .sx_rc(r$rc, "Fine-Gray weights") }
  k <- seq_len(m)
  data.frame(id = r$id[k] + 1L, start = r$start[k], stop = r$stop[k], status = r$st[k], w = r$w[k])
}

S7::method(predict, FineGrayFit) <- function(object, newdata = NULL, times, se = FALSE, level = 0.95, threads = 1L, ...) {
  .sx_check_args()
  if (missing(times)) stop("predict(): times are needed: the cumulative incidence is predicted at given times", call. = FALSE)
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "fg()", object@cause, "type")
  .refuse_rmtl_type(list(...), "fg()")
  .sx_same_cause(object@cause, list(...)$cause)
  if (isTRUE(se))
    return(.fg_predict_se(object, newdata, times, stats::predict(object, newdata, times), level, threads))
  Xn <- .sx_newX(object, newdata); nr <- nrow(Xn); nt <- length(times)
  out <- matrix(0, nr, nt, dimnames = list(NULL, paste0("t=", times)))
  cif <- function(X, H, o) {                                    # one baseline H for all rows of X (offset o, or none)
    r <- .C(SX_subdist_cif, as.integer(nrow(X)), as.integer(ncol(X)), .rm(X), as.integer(!is.null(o)),
            if (is.null(o)) double(1) else as.double(o), as.double(object@coefficients), as.integer(nt), as.double(H),
            out = double(nrow(X) * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "prediction")
    r$out
  }
  at <- .sx_centred(object@X, object@coefficients, Xn); Xn <- at$Xn
  if (isTRUE(object@scan)) {
    n <- object@n; p <- length(object@coefficients)
    r <- .C(SX_fg_baseline, as.integer(n), as.integer(p), object@time, object@status, .rm(at$X), object@cause,
            as.double(object@coefficients), time = double(n), cumhaz = double(n), m = integer(1), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "baseline subdistribution hazard")
    k <- seq_len(r$m)
    return(.matrix_rm(cif(Xn, .step_at(r$time[k], r$cumhaz[k], times, 0), NULL), nr, nt, list(NULL, paste0("t=", times))))
  }
  # unified estimator: the baseline of every model stratum at x = 0 and offset 0 (P2), the offset of the new rows from newdata (P1)
  bh <- .fg_fit_baseline(object@time, object@status, at$X, object@coefficients, object@cause, object@entry, object@weights,
                         object@offset, object@strata, object@cens_group, object@entry_weights %||% "zhang", cens_z = object@cens_z, trunc_z = object@trunc_z)
  sn <- .sx_newstrata(object, newdata)
  on <- .sx_newoffset(object, newdata)
  sg <- if (is.null(sn)) rep(0L, nr) else as.integer(sn)
  for (s in unique(sg)) {
    rows <- which(sg == s)
    b <- bh[bh$stratum == s, , drop = FALSE]
    H <- .step_at(b$time, b$cumhaz, times, 0)
    out[rows, ] <- .matrix_rm(cif(Xn[rows, , drop = FALSE], H, if (is.null(on)) NULL else on[rows]), length(rows), nt)
  }
  out
}

#' Cause-specific hazards regression for competing risks
#'
#' @description
#' Fits one hazard model per cause, each describing the rate of that cause among subjects still free
#' of all events, and combines them into the cumulative incidence of every cause. With
#' \code{baseline = "cox"} (default) each cause gets a Cox model; with a parametric
#' \code{baseline} each cause gets a parametric hazard model as in \code{\link{parsurv}}.
#'
#' \strong{Use it when} there are competing events and the question is about the mechanism: how a
#' covariate changes the rate at which each cause occurs (aetiology), or when absolute risks of all
#' causes are needed that are coherent (they never add up to more than 1).
#' \strong{Use something else when}
#' \itemize{
#'   \item the effect of covariates on the cumulative incidence of one cause is wanted as a single
#'     number: \code{\link{fg}} (or \code{\link{directcif}}). Reporting both kinds of model is
#'     recommended (Latouche et al. 2013);
#'   \item there is a single event type: \code{\link{cox}} or \code{\link{parsurv}}.
#' }
#' @param formula \code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ..., K =
#'   cause. The same covariates enter the model of every cause. \code{Event(time, status, entry =
#'   entry)} for delayed entry and, with a Cox baseline, for (start, stop] rows with time-varying
#'   covariates. The right-hand side may contain \code{strata(...)} (a baseline hazard per stratum
#'   for every cause, as in \code{\link{cox}}; with a parametric baseline the stratum indicators enter
#'   the linear predictor and every shape parameter of each cause, as in \code{\link{parsurv}}) and
#'   \code{cluster(id)} (robust variance). \code{offset(v)} adds the known term \eqn{v} to the linear predictor of
#'   every cause, \eqn{\eta_k = x^\top\beta_k + v}, with coefficient 1 (on the log hazard scale for
#'   the Cox baseline and parametric PH models, on the log time scale for parametric AFT models, as in
#'   \code{\link{parsurv}}); \code{predict(fit, newdata)} needs its variables in \code{newdata}. A model without covariates
#'   that has an offset (here or in \code{cause_offset}) estimates only the baselines, for example to recalibrate a published model.
#' @param data a data frame. Rows with missing values are removed.
#' @param ties Cox baseline: \code{"efron"} (default) or \code{"breslow"}, as in \code{\link{cox}}.
#' @param product_limit Cox baseline: how the probability of being free of all events is computed
#'   for the cumulative incidence. \code{TRUE} (default): as a product-limit
#'   \eqn{\prod (1 - d\Lambda)}, as \pkg{riskRegression} does; \code{FALSE}:
#'   \eqn{\exp\{-\sum_k \Lambda_k(t)\}}. The difference is small except with few subjects at risk.
#' @param baseline \code{"cox"}, or one of the distributions of \code{\link{parsurv}}
#'   (\code{"exponential"}, \code{"weibull"}, \code{"gompertz"}, \code{"lognormal"},
#'   \code{"loglogistic"}, \code{"gengamma"}, \code{"rp"}, \code{"pwexp"}). A vector gives one
#'   distribution per cause, for example \code{c("weibull", "gompertz")}. Cox and parametric
#'   baselines cannot be mixed.
#' @param scale parametric baselines: \code{"PH"} or \code{"AFT"}, one value or one per cause;
#'   default as in \code{\link{parsurv}}. No effect with \code{baseline = "cox"}, but another word is refused.
#' @param df,knots,cuts spline (\code{"rp"}) and piecewise exponential (\code{"pwexp"})
#'   baselines, as in \code{\link{parsurv}}; by default knots and cut points are chosen from the
#'   events of each cause. Knots and cut points that are given hold for every cause; a list with one vector per cause is refused.
#' @param max_iter,tol iteration limit and convergence tolerance.
#' @param robust robust (sandwich) variance of Lin and Wei (1989) for every cause, with the Cox and
#'   the parametric baselines; always used with \code{cluster()}. With a parametric baseline the
#'   model-based variance of each cause stays in \code{fit@models[[k]]@vcov_model}, and the printed
#'   likelihood ratio tests are replaced by the robust Wald tests.
#' @param cause_offset offsets that belong to one cause only, a named list of one-sided
#'   formulas, for example \code{list("1" = ~ o1, "2" = ~ log(w))}. The names are cause numbers; a
#'   cause not listed has none. The linear predictor of cause \eqn{k} is
#'   \eqn{x^\top\beta_k + v + u_k}, with \eqn{v} the \code{offset()} terms of the formula (all causes) and \eqn{u_k}
#'   the expression of cause \eqn{k}; the sum is formed in the core. \code{predict(fit, newdata)}
#'   needs all their variables in \code{newdata}, and so do \code{\link{cif_data}} and
#'   \code{\link{cif_plot}} with \code{newdata} (the typical profile uses the mean offset, the marginal
#'   curve the offsets of the sample, \code{type = "unadjusted"} ignores them), and \code{\link{hazard_plot}}.
#'   Available with the Cox and the parametric baselines (with a parametric baseline each cause is
#'   fitted with its own offset by the engine of \code{\link{parsurv}}). \code{\link{time_effects}}
#'   carries the offsets into its refits (Cox baseline).
#' @details
#' \subsection{The model}{
#' The cause-specific hazard of cause \eqn{k},
#' \eqn{h_k(t) = \lim P(t \le T < t + dt, \mathrm{cause} = k \mid T \ge t)/dt}, is modelled as
#' \eqn{h_k(t \mid x) = h_{k0}(t) \exp(\beta_k^\top x)} (Prentice et al. 1978). Each cause is fitted
#' separately, with the subjects who had another cause censored at their event time: the likelihood
#' factorises over causes, so this is the maximum likelihood estimate of the joint model, and each
#' cause-specific Cox model is identical to \code{survival::coxph} on \code{Surv(time, status == k)}.
#' With a parametric baseline each cause is the model of \code{\link{parsurv}} with the same strata,
#' offset (shared plus that of the cause) and clusters, fitted to \code{status == k}; a stratum has its
#' own intercept and shape parameters in every cause, so for a Weibull AFT model cause \eqn{k} equals
#' \code{survival::survreg(Surv(time, status == k) ~ x + g + strata(g))}.
#' }
#' \subsection{Cumulative incidence}{
#' \deqn{F_k(t \mid x) = \int_0^t S(u- \mid x)\, h_k(u \mid x)\,du, \qquad
#'       S(t \mid x) = \exp\Big\{-\sum_j \Lambda_j(t \mid x)\Big\}}
#' (Kalbfleisch and Prentice 2002, Section 8.2). With a Cox baseline this is a sum over event times
#' with the Breslow baseline hazards (Benichou and Gail 1990), as in \code{riskRegression::CSC}; for
#' a subject in stratum \eqn{s}, the baseline hazards of that stratum are used. With a parametric
#' baseline the integral is computed numerically (20-point Gauss-Legendre on a fine partition of the
#' time axis, refined until the increase of the incidences of all causes over each part equals the decrease of the event-free
#' probability to \eqn{10^{-11}}{1e-11}), with delta-method standard errors (Hinchliffe and Lambert 2013). Either way the
#' cumulative incidences of all causes and the event-free probability add up to one.
#' }
#' @section Interpreting the coefficients:
#' \itemize{
#'   \item The printed effect for cause \eqn{k} is the \strong{cause-specific hazard ratio}: the
#'     factor by which a covariate multiplies the rate of cause \eqn{k} \emph{among subjects who are
#'     still free of every event}. It is read like the HR of \code{\link{cox}}.
#'   \item A cause-specific HR does not translate into the risk of the cause: a covariate that does
#'     not change the hazard of cause 1 but lowers that of cause 2 increases the cumulative incidence
#'     of cause 1 (subjects survive longer to experience it). Look at the effects on \emph{all}
#'     causes together, and at the predicted cumulative incidences:
#'     \code{predict(fit, newdata, times, cause)} or \code{plot(fit, newdata)}.
#'   \item In aetiological questions (does exposure X cause the disease?) the cause-specific HR is the
#'     quantity of interest; for prognosis (what is the risk of this patient?) the cumulative
#'     incidence is (Andersen et al. 2012; Latouche et al. 2013).
#' }
#' A sentence for a report: \emph{"Treatment reduced the rate of relapse (cause-specific HR 0.65,
#' 95\% CI 0.50 to 0.85) and did not change the rate of death without relapse (HR 1.05, 0.75 to
#' 1.47); the predicted 5-year cumulative incidence of relapse was 22\% versus 31\%."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Proportional cause-specific hazards}{one Cox model per cause: check each with
#'     \code{ph_test(fit)}, which tests every cause.}
#'   \item{Parametric baselines}{\code{hazard_plot(fit)} compares the fitted and non-parametric
#'     cause-specific hazards; \code{AIC()} compares distributions (for all causes together).}
#'   \item{Independent censoring}{as in \code{\link{cox}}; the competing events themselves are
#'     not censoring, and need no independence assumption for the cause-specific hazards.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{WARNING: the fit did NOT converge} (for a cause)}{usually a cause with very few
#'     events, or separation; report that cause with care or merge rare causes.}
#'   \item{\code{baseline: 'cox' cannot be mixed with parametric distributions}}{choose all Cox or all
#'     parametric baselines.}
#'   \item{\code{at least one covariate or an offset() is needed}}{for no covariates use \code{\link{aj}}.}
#'   \item{\code{cause k: no events of this cause in the data}}{the causes are numbered 1, 2, ... up to the largest status, and one of
#'     them does not occur; number the causes of the data without a gap.}
#'   \item{\code{anova: model 1 is not nested in model 2}}{the models differ in the outcome, \code{cause_offset}, strata, ties, scale or
#'     the knots of a cause; compare such models with \code{AIC()}. With a robust variance \code{anova} warns that the likelihood-ratio
#'     test ignores the clusters.}
#'   \item{\code{newdata must contain the variables of the offset of cause k (...)}}{a model with
#'     \code{offset()} or \code{cause_offset} predicts only for new rows that have every offset variable;
#'     an offset is never taken as 0 silently.}
#'   \item{\code{newdata does not have the strata variable(s)} / \code{newdata has strata that are not in the data}}{a
#'     stratified model predicts only for strata it was fitted to; give the strata variables in \code{newdata}.}
#'   \item{\code{a linear combination of the other covariates and strata}}{a covariate that is constant within
#'     the strata (or equal to a stratum indicator) cannot be estimated next to them; the whole model is refused, with the Cox and
#'     the parametric baselines. Remove the covariate, or the \code{strata()} term.}
#'   \item{\code{cumulative incidence: ... were limited to 1}}{the Cox models give a hazard increment so large that the
#'     incidences of the causes together would pass 1; this happens where very few subjects are at risk (the latest event
#'     times, or the first ones with delayed entry), for subjects with a high predicted risk. The increment is cut so that
#'     the sum is 1 (an extension; other values are not changed). Such an estimate is not reliable: use earlier times or
#'     fewer strata, or a parametric \code{baseline}.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint} (one element per cause),
#'     \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}, \code{predict} (cumulative incidence, \code{\link{predict.SurvX}}),
#'     \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (= \code{\link{cif_plot}}),
#'     \code{formula}, \code{model.matrix}, \code{update}, \code{anova}.}
#'   \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}} (cumulative incidence of every cause for chosen
#'     covariate values, with intervals).}
#'   \item{Checks of the model}{\code{\link{ph_test}} and \code{\link{time_effects}} with the Cox baseline (one test per
#'     cause).}
#'   \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}},
#'     \code{\link{model_scan}}.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Offsets}{\code{offset()} and \code{cause_offset} with both baselines are carried by \code{predict},
#'     \code{\link{cif_data}}, \code{\link{cif_plot}}, \code{\link{hazard_plot}}, \code{residuals},
#'     \code{\link{adjusted_risk}}, \code{\link{assess}} and \code{\link{cindex}}.}
#'   \item{Refused, with a message}{\code{ph_test} and \code{time_effects} with a parametric baseline (they need the Cox
#'     partial likelihood); \code{tt()} and \code{frailty()} terms.}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}; 82 data sets with and without ties, strata and delayed entry): coefficients
#' agree with \code{survival::coxph} for each cause to \eqn{6 \times 10^{-7}} and variances to
#' \eqn{4 \times 10^{-10}}; predicted cumulative incidences agree with \code{riskRegression::CSC} to
#' \eqn{4 \times 10^{-7}} (stratified: \eqn{5 \times 10^{-10}}). In a Monte Carlo study (1000
#' replications, \eqn{n} = 200 to 1000) the 95\% intervals covered 94.5 to 97.3\%. On
#' \eqn{n = 10000}, a fit takes about 0.01 s (\code{riskRegression::CSC}: 0.07 s). With a parametric
#' baseline and \code{offset()} plus \code{cause_offset} (Weibull and log-normal AFT), coefficients,
#' log-likelihoods and standard errors agree with \code{survival::survreg} fitted per cause with the
#' offset of that cause to \eqn{10^{-12}}; a zero offset gives results identical to no offset; with
#' an offset \eqn{x b_0} the cumulative incidence agrees with numerical integration of the Weibull
#' hazards to \eqn{10^{-6}}. With \code{strata()}, \code{cluster()} and offsets (Weibull AFT, three strata),
#' coefficients agree with \code{survreg(... ~ x + g + strata(g) + cluster(id))} per cause to
#' \eqn{4 \times 10^{-9}}, log-likelihoods to \eqn{5 \times 10^{-7}} (SurvX higher) and robust standard
#' errors to \eqn{10^{-10}} (\eqn{n} up to 100000; SurvX 2.4 to 3.6 times faster than the two
#' \code{survreg} fits; \code{tests/testthat/test-csc-par-offset.R}).
#' @return
#' With \code{baseline = "cox"}: an S7 object of class \code{CSCFit}; with a parametric baseline:
#' class \code{ParCSCFit}. In both, \code{fit@models} holds the fit of each cause and \code{fit@K} the
#' number of causes; \code{coef(fit)} and \code{vcov(fit)} are lists with one element per cause;
#' \code{logLik()} and \code{AIC()} refer to all causes together.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)}, \code{summary(fit)} \tab one table of cause-specific HRs per cause, with
#'     likelihood ratio tests and \code{Reading:} lines \cr
#'   \code{\link{estimates}(fit)} \tab all causes in one data frame, with a \code{cause} column \cr
#'   \code{predict(fit, newdata, times, cause)} \tab cumulative incidence of the cause; parametric
#'     fits also \code{type = "survival"} (free of all events) and \code{se = TRUE} \cr
#'   \code{plot(fit)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative incidence
#'     curves of all causes, with bootstrap (Cox) or delta-method (parametric) intervals \cr
#'   \code{\link{ph_test}(fit)}, \code{residuals(fit)} \tab checks per cause \cr
#'   \code{\link{hazard_plot}(fit)} \tab parametric fits: fitted against non-parametric hazards \cr
#' }
#' @references
#' \emph{Cause-specific hazards:}
#' Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978). The
#'   analysis of failure times in the presence of competing risks. Biometrics 34:541-554.
#' Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed.
#'   Wiley, Chapter 8.
#'
#' \emph{Cox models per cause:}
#' Cox DR (1972). Regression models and life-tables. Journal of the Royal Statistical Society,
#'   Series B 34:187-220.
#' Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.
#' Efron B (1977). The efficiency of Cox's likelihood function for censored data. Journal of the
#'   American Statistical Association 72:557-565.
#' Andersen PK, Gill RD (1982). Cox's regression model for counting processes: a large sample study.
#'   Annals of Statistics 10:1100-1120.
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
#'   the American Statistical Association 84:1074-1078.
#'
#' \emph{Absolute risks:}
#' Benichou J, Gail MH (1990). Estimates of absolute cause-specific risk in cohort studies.
#'   Biometrics 46:813-826.
#' Hinchliffe SR, Lambert PC (2013). Flexible parametric modelling of cause specific hazards to
#'   estimate cumulative incidence functions. BMC Medical Research Methodology 13:13.
#'
#' \emph{Parametric models:}
#' Lawless JF (2003). Statistical Models and Methods for Lifetime Data, 2nd ed. Wiley.
#'
#' \emph{Interpretation:}
#' Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should
#'   report results on all cause-specific hazards and cumulative incidence functions. Journal of
#'   Clinical Epidemiology 66:648-653.
#' Andersen PK, Geskus RB, de Witte T, Putter H (2012). Competing risks in epidemiology:
#'   possibilities and pitfalls. International Journal of Epidemiology 41:861-870.
#'
#' All references: \code{sx_references("csc")}.
#' @seealso
#' \code{\link{fg}} and \code{\link{directcif}} (models for the cumulative incidence),
#' \code{\link{aj}}, \code{\link{cif_plot}}, \code{\link{cox}}, \code{\link{parsurv}},
#' \code{\link{predict.SurvX}}.
#' @examples
#' set.seed(2)
#' n <- 300
#' d <- data.frame(treat = rbinom(n, 1, 0.5), age = round(rnorm(n, 60, 10)))
#' t1 <- rweibull(n, 1.3, 3 * exp(0.4 * d$treat))        # relapse, delayed by treatment
#' t2 <- rweibull(n, 0.9, 5 * exp(-0.02 * (d$age - 60)))  # death without relapse
#' cens <- runif(n, 0, 6)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#'
#' ## 1. cause-specific Cox models for both causes
#' fit <- csc(Event(time, status) ~ treat + age, d)
#' fit
#'
#' ## 2. absolute risk of relapse at 1 and 3 years
#' nd <- data.frame(treat = 0:1, age = 60)
#' predict(fit, nd, times = c(1, 3), cause = 1)
#'
#' ## 3. parametric cause-specific hazards, one distribution per cause
#' fw <- csc(Event(time, status) ~ treat + age, d, baseline = c("weibull", "weibull"))
#' predict(fw, nd, times = 3, cause = 1, se = TRUE)
#' AIC(fw, csc(Event(time, status) ~ treat + age, d, baseline = "lognormal"))
#'
#' ## 4. a known effect of age on the rate of death without relapse, as an offset of cause 2
#' fo <- csc(Event(time, status) ~ treat, d, baseline = "weibull",
#'           cause_offset = list("2" = ~ -0.02 * (age - 60)))
#' predict(fo, nd, times = 3, cause = 2)
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
csc <- function(formula, data, ties = c("efron", "breslow"), product_limit = TRUE, baseline = "cox", scale = NULL,
                df = 3L, knots = NULL, cuts = NULL, max_iter = 200L, tol = 1e-10, robust = FALSE, cause_offset = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); ties <- match.arg(ties)
  if (!is.character(baseline)) stop("baseline must be \"cox\" or the names of parametric distributions, one for all causes or one per cause", call. = FALSE)
  parametric <- any(baseline != "cox")
  if (!is.null(scale) && !all(toupper(scale) %in% c("PH", "AFT"))) stop("scale must be \"PH\" or \"AFT\", one for all causes or one per cause", call. = FALSE)
  if (parametric && any(baseline == "cox")) stop("baseline: 'cox' cannot be mixed with parametric distributions", call. = FALSE)
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) stop("robust must be TRUE or FALSE", call. = FALSE)
  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "csc()", specials_ok = TRUE, offset_ok = TRUE)
  if (max(f$status) < 1L) stop("no events", call. = FALSE)
  if (parametric) {
    co <- .sx_cause_offsets(cause_offset, if (missing(data)) NULL else data, f, max(f$status))
    robust <- robust || !is.null(f$cluster)
    return(.pcsc(cl, f, baseline, scale, max_iter, tol, df, knots, cuts, co = co, robust = robust))
  }
  K <- max(f$status)
  if (ncol(f$X) < 1L && is.null(f$offset) && is.null(cause_offset)) stop("at least one covariate or an offset() is needed", call. = FALSE)
  robust <- isTRUE(robust) || !is.null(f$cluster)
  co <- .sx_cause_offsets(cause_offset, if (missing(data)) NULL else data, f, K)
  off_k <- function(k) {                         # shared + cause-specific offset of cause k (sum formed in the core)
    sh <- f$offset; ck <- co$values[[k]]
    if (is.null(sh)) ck else if (is.null(ck)) sh else .sx_ew("add", sh, ck)
  }
  models <- lapply(seq_len(K), function(k) .sx_of_cause(k, {
    st <- .sx_cause_events(f$status, k)
    ok <- off_k(k)
    m <- .cox_fit(f$time, st, f$X, NULL, ties, max_iter, tol, f$entry, f$strata, ok)
    m$vcov_model <- m$vcov
    if (robust) m$vcov <- .cox_robust(m, f$time, st, f$X, NULL, ties, f$entry, f$strata, f$cluster, ok)
    m
  }))
  names(models) <- paste0("cause", seq_len(K))
  CSCFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, models = models, K = as.integer(K),
         ties = ties, product_limit = isTRUE(product_limit), n = length(f$time), time = f$time, status = f$status, X = f$X,
         entry = f$entry, strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars,
         cluster = f$cluster, robust = robust, offset = f$offset, offset_terms = f$offset_terms,
         cause_offset = co$values, cause_offset_formulas = co$formulas)
}

# the fit of cause k: an error names the cause
.sx_of_cause <- function(k, expr) tryCatch(expr, error = function(e) stop("cause ", k, ": ", conditionMessage(e), call. = FALSE))
.sx_cause_events <- function(status, k) {
  st <- as.integer(status == k)
  if (!any(st == 1L)) stop("no events of this cause in the data; number the causes of the data 1, 2, ... without a gap", call. = FALSE)
  st
}

# the core keeps the incidences of the causes together at 1 or below; say so when it had to
.sx_warn_capped <- function(capped) if (any(capped == 1L))
  warning("cumulative incidence: for ", sum(capped), " row(s) the estimated incidences of the causes together passed 1 and were limited ",
          "to 1 (large hazard increments where very few subjects are at risk, for example at the first event times with delayed entry); ",
          "the estimates of these rows are not reliable", call. = FALSE)

# cumulative incidence from cause-specific Cox models with strata or (entry, time] data:
# F_k(t) = sum_{u <= t} S(u-) dLambda_k(u | x), S from all causes (product-limit or exponential),
# with the baseline hazards of the subject's stratum (Benichou & Gail 1990; Kalbfleisch & Prentice 2002, Sec. 8.2)
# offs: list of K offsets of the rows Xn (NULL where a cause has none), see .csc_offset
.csc_cif_general <- function(object, Xn, sn, times, cause, offs = NULL, from = -Inf) {   # from: only jumps after this time (landmark prediction)
  K <- object@K; nr <- nrow(Xn)
  # the increments take rows x event times numbers per cause: long inputs are taken in blocks, which changes no value
  block <- max(1L, 2000000L %/% max(1L, sum(object@status > 0L)))
  if (nr > block) {
    out <- matrix(0, nr, length(times), dimnames = list(NULL, paste0("t=", times)))
    for (first in seq.int(1L, nr, by = block)) {
      i <- first:min(nr, first + block - 1L)
      out[i, ] <- .csc_cif_general(object, Xn[i, , drop = FALSE], sn[i], times, cause,
                                   if (!is.null(offs)) lapply(offs, function(o) o[i]), from)
    }
    return(out)
  }
  at <- .sx_centred(object@X, lapply(object@models, `[[`, "coefficients"), Xn); Xn <- at$Xn
  bh <- lapply(seq_len(K), function(k) .csc_baseline(object, k, at$X))
  out <- matrix(0, nr, length(times), dimnames = list(NULL, paste0("t=", times)))
  tj <- sort(unique(unlist(lapply(bh, `[[`, "time"))))
  if (!nr || !length(tj)) return(out)
  sv <- if (is.null(sn)) integer(nr) else as.integer(sn)
  # hazard increments of every row on the common grid (zero where a stratum has no jump)
  lp <- .C(SX_limit_predictors, as.integer(K), as.integer(nr), lp = as.double(unlist(lapply(seq_len(K), function(k) .sx_linpred(Xn, object@models[[k]]$coefficients, offs[[k]])))),
           rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(lp$rc, "linear predictors")
  lp <- matrix(lp$lp, nr, K)
  dHs <- lapply(seq_len(K), function(k) .sx_hazard_inc(bh[[k]], sv, tj, lp[, k]))
  if (is.finite(from)) {                     # landmark prediction: only the jumps after `from` count, S(. | from) starts there
    keep <- matrix(.sx_ew("add", .sx_cmp("gt", tj, from), 0), nr, length(tj), byrow = TRUE)
    dHs <- lapply(dHs, function(h) .sx_ew("mul", h, keep))
  }
  r <- .C(SX_cum_predict, 2L, as.integer(nr), length(tj), as.double(tj), as.integer(K), unlist(lapply(dHs, .rm)),
          as.integer(cause - 1L), as.integer(isTRUE(object@product_limit)), length(times), as.double(times),
          out = double(nr * length(times)), capped = integer(nr), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "cumulative incidence")
  .sx_warn_capped(r$capped)
  out[] <- .matrix_rm(r$out, nr, length(times))
  out
}

S7::method(predict, CSCFit) <- function(object, newdata = NULL, times, cause = 1L, ...) {
  .sx_check_args()
  if (missing(times)) stop("predict(): times are needed: the cumulative incidence is predicted at given times", call. = FALSE)
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "csc()", NULL, "type")
  .refuse_rmtl_type(list(...), "csc()")
  if (cause > object@K) stop("cause ", cause, " does not occur in the data", call. = FALSE)
  Xn <- .sx_newX(object, newdata)
  # offsets of the new rows (P1: the variables must be in newdata); NULL for a cause without offset
  offs <- if (.csc_has_offset(object)) lapply(seq_len(object@K), function(k) .csc_offset(object, k, newdata)) else NULL
  if (!is.null(object@strata) || !is.null(object@entry))
    return(.csc_cif_general(object, Xn, .sx_newstrata(object, newdata), times, as.integer(cause), offs))
  n <- object@n; p <- ncol(object@X); K <- object@K; nn <- nrow(Xn)
  B <- do.call(rbind, lapply(object@models, function(m) m$coefficients))
  # the core forms shared + cause-specific itself: pass the shared offset and a K x n matrix of cause-specific ones
  has_o <- !is.null(object@offset); has_oc <- !is.null(object@cause_offset)
  oc <- function(L, m) if (!has_oc) double(1) else .rm(do.call(rbind, lapply(seq_len(K), function(k) if (is.null(L[[k]])) double(m) else L[[k]])))
  ocn <- if (has_oc) lapply(seq_len(K), function(k) .csc_cause_only(object, k, newdata)) else NULL
  r <- .C(SX_csc_cif, as.integer(n), as.integer(p), object@time, object@status, .rm(object@X), as.integer(K),
          .rm(B), as.integer(object@ties == "efron"), as.integer(nn), .rm(Xn), as.integer(object@product_limit),
          as.integer(has_o), if (has_o) as.double(object@offset) else double(1),
          as.integer(has_oc), oc(object@cause_offset, n),
          if (has_o) as.double(.sx_newoffset(object, newdata)) else double(1), oc(ocn, nn),
          length(times), as.double(times),                        # the core returns the curves at these times only
          time = double(n), cif = double(nn * length(times) * K), m = integer(1), capped = integer(nn), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "csc prediction")
  .sx_warn_capped(r$capped)
  # the values are ordered by subject, time and cause
  out <- t(matrix(r$cif[seq.int(cause, by = K, length.out = nn * length(times))], length(times), nn))
  dimnames(out) <- list(NULL, paste0("t=", times))
  out
}
