\name{fg}
\alias{fg}
\title{Fine-Gray regression for the cumulative incidence of a competing risk}
\usage{
fg(
  formula,
  data,
  cause = 1L,
  variance = c("robust", "model", "bootstrap", "analytic"),
  max_iter = 50L,
  tol = 1e-10,
  B = 200L,
  seed = NULL,
  rng = c("R", "core"),
  weights = NULL,
  censoring_strata = NULL,
  entry_weights = c("zhang", "geskus"),
  censoring = NULL,
  truncation = NULL
)
}
\arguments{
\item{formula}{a formula with \code{\link{Event}()} on the left and the covariates on the right:
\tabular{ll}{
\code{Event(time, status)} \tab one row per subject, right-censored \cr
\code{Event(time, status, entry = entry)} \tab delayed entry (left truncation) \cr
}
\code{status} is 0 for censored and 1, 2, ... for the event types (a factor with the first
level meaning censored also works, see \code{\link{Event}}). Covariates as in
\code{\link[stats]{lm}}: numeric, factors, interactions, transformations, splines.
\code{strata(g)} stratifies the baseline subdistribution hazard (and, unless \code{censoring_strata}
is given, the estimation of the censoring distribution); \code{cluster(id)} groups subjects for the
robust variance; \code{offset(v)} adds a known term to the linear predictor and may stand alone (\code{~ offset(v)}: only the
baseline is estimated). See the section
\sQuote{Weights, strata, clusters, offset and censoring groups}.}

\item{data}{a data frame with the variables of the formula. Rows with missing values in any of
them are removed.}

\item{cause}{the event type of interest (default 1). All other non-zero codes are competing
events.}

\item{variance}{the standard errors. Default: \code{"robust"} without delayed entry and
\code{"analytic"} with delayed entry. \code{"robust"}: the sandwich variance of Fine and Gray (1999,
Section 4), which accounts for the estimated censoring weights; with delayed entry it treats the
weights as known. \code{"bootstrap"}: the variance of the estimates over \code{B} bootstrap samples
of the subjects; the most accurate choice with delayed entry in small samples (n below about
300; see Validation), at the cost of \code{B} refits. \code{"analytic"}: the exact infinitesimal jackknife of the
case weights (Zhang, Zhang and Fine 2011; Bellach et al. 2020), which includes the estimation of the
censoring, entry and all-cause distributions; with delayed entry it replaces the bootstrap at the cost of
about one further iteration of the fit; without delayed entry it equals \code{"robust"}. \code{"model"}: the
inverse information of the weighted partial likelihood, kept for comparison; not valid for inference
in general. The robust and model-based variances are always stored in the fit.}

\item{max_iter}{maximum number of Newton-Raphson iterations (default 50).}

\item{tol}{convergence tolerance on the relative change of the log pseudo-likelihood (one number in (0, 1)).}

\item{B}{\code{variance = "bootstrap"}: number of bootstrap samples (default 200; 500 or more for
final results).}

\item{seed}{\code{variance = "bootstrap"}: seed of the resampling: a whole number, or
\code{NULL} (default) to take the seed from the random numbers of the session (so that
\code{set.seed()} before the call governs the result). With \code{rng = "R"} and a number the
state of the session's generator is left as it was; with \code{rng = "core"} a whole number is
required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{weights}{non-negative case weights, one per row of \code{data} (default none). They enter the
estimates of the censoring and entry distributions as well as the score, so that integer weights are
the same as repeated rows; a zero weight is the same as removing the row.}

\item{censoring_strata}{a one-sided formula, for example \code{~ site} or \code{~ strata(site, sex)},
that defines the groups in which the censoring distribution (and, with delayed entry, the entry
distribution) are estimated. Default: the model \code{strata()} (or one pooled group). After the last observation of a
group its censoring distribution is unknown, and its subjects with a competing event leave the risk set, also with \code{censoring}
(as in \code{cmprsk::crr(cengroup = )}).}

\item{entry_weights}{\code{"zhang"} (default) or \code{"geskus"}: the weights of subjects with a competing
event under delayed entry (Zhang, Zhang and Fine 2011; Geskus 2011). They are equal without tied
times; with ties the coefficients differ slightly. Ignored without delayed entry.}

\item{censoring}{a one-sided formula, for example \code{~ age + sex}, giving the covariates of a Cox
regression model for the \emph{censoring time} (default \code{NULL}: the Kaplan-Meier estimate of the censoring
distribution, which assumes censoring does not depend on covariates). Use it when who is censored early depends on
covariates (for example sicker or older patients drop out sooner): the Kaplan-Meier weights are then biased and
so are the coefficients (see Validation). The model has a Breslow baseline in each censoring group
(\code{censoring_strata}, default the model \code{strata()}) and one coefficient per covariate, the same in every
group; the case \code{weights} are used. The variance (\code{"robust"}, \code{"analytic"}) includes the estimation of
the censoring model. With delayed entry the censoring model is fitted with the entry times (risk set
\eqn{\{\mathrm{entry} < s \le \mathrm{time}\}}); this is not yet available together with model strata or
\code{censoring_strata}. Factors: the first level is the reference.}

\item{truncation}{a one-sided formula, for example \code{~ age + sex}, used only with delayed entry and together with
\code{censoring}: the covariates of a Cox model in reversed time for the \emph{entry time}, so that the distribution of
the entry time may depend on covariates. Every subject then receives the case weight \eqn{1/\hat H(Y_i \mid z_i)}
(Vakulenko-Lagun et al. 2022; Wang, Ying and Xu 2024); \code{print} reports the distribution of these weights and warns when some
are large. Default \code{NULL} with \code{censoring}: the entry time does not depend on covariates (marginal entry distribution).}
}
\value{
An S7 object of class \code{FineGrayFit}. Main slots: \code{coefficients}, \code{vcov} (robust, bootstrap
or model, as requested), \code{vcov_robust}, \code{vcov_model}, \code{vcov_boot}, \code{loglik} (log
pseudo-likelihood), \code{loglik_null}, \code{cause}, \code{n}, \code{nevent}, \code{converged}.

Methods:
\tabular{ll}{
  \code{print(fit)}, \code{summary(fit)} \tab sHRs with intervals and p-values and the
    \code{Reading:} lines \cr
  \code{\link{estimates}(fit)} \tab the table as a data frame \cr
  \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{nobs} \tab extractors \cr
  \code{predict(fit, newdata, times)} \tab cumulative incidence of the cause, one row per row of
    \code{newdata}, one column per time; with \code{se = TRUE} a list of \code{cif}, \code{se},
    \code{lower} and \code{upper} (complementary log-log limits at \code{level}, from the
    infinitesimal jackknife of the coefficients and of the baseline hazard, the estimation of the
    weights included; Zhang, Zhang and Fine 2011); \code{threads} shares this work without
    changing the result \cr
  \code{\link{cif_coherent}} \tab makes the incidences of several causes add up to at most one \cr
  \code{plot(fit, ...)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative
    incidence curves, with bootstrap intervals and adjusted (marginal) curves \cr
  \code{\link{brier_score}}, \code{\link{auc_t}}, \code{\link{compare_models}} \tab predictive
    performance \cr
}
}
\description{
Fits the proportional subdistribution hazards model of Fine and Gray (1999): the effect of
covariates on the \emph{cumulative incidence} of one cause (the probability of having that event
by time \eqn{t} when other events compete with it). Inverse-probability-of-censoring weights, the
robust variance of Fine and Gray, and delayed entry (Geskus 2011) are supported.

\strong{Use it when} there are several event types (status 0 = censored, 1, 2, ... = causes) and
the question is how covariates change the \emph{risk} (absolute probability) of one cause, for
prognosis or prediction.
\strong{Use something else when}
\itemize{
  \item the question is about the mechanism, the rate at which the cause occurs among those still
    event-free: \code{\link{csc}} (cause-specific hazards). Reporting both is recommended
    (Latouche et al. 2013);
  \item a parametric cumulative incidence is wanted, a proportional odds link, or estimates for
    all causes jointly: \code{\link{directcif}};
  \item there is only one event type: \code{\link{cox}};
  \item no covariates, only groups: \code{\link{aj}} and \code{\link{gray_test}}.
}
}
\details{
\subsection{The model}{
The subdistribution hazard of cause 1 is \eqn{\lambda_1(t) = -d \log\{1 - F_1(t)\} / dt}, with
\eqn{F_1(t) = P(T \le t, \mathrm{cause} = 1)} the cumulative incidence. The model is
\deqn{\lambda_1(t \mid x) = \lambda_{10}(t) \exp(\beta^\top x), \qquad
      F_1(t \mid x) = 1 - \exp\{-\Lambda_{10}(t) e^{\beta^\top x}\}.}
Subjects who have a competing event stay in the risk set after their event, with a weight that
decreases as the probability of still being under observation decreases.
}
\subsection{Estimation}{
Without delayed entry: the weighted partial likelihood of Fine and Gray (1999) with weights
\eqn{\hat G(t-)/\hat G(T_i-)}, where \eqn{\hat G} is the Kaplan-Meier estimate of the censoring
distribution; Breslow handling of tied event times. The computation uses a forward-backward scan
in linear time (as proposed by Kawaguchi et al. 2021), which is why \code{fg()} is fast on large
data. The robust variance is the sandwich of Fine and Gray (1999), with the term for the estimated
censoring distribution; ties between censoring and event times follow \code{cmprsk::crr}.

With delayed entry: the weights of Geskus (2011),
\eqn{\hat G(t-)\hat H(t-)/\{\hat G(T_i-)\hat H(T_i-)\}}, with \eqn{\hat G} the product-limit
estimate of the censoring distribution among subjects under observation and \eqn{\hat H} the
reverse-time product-limit estimate of the entry distribution. The model is then a weighted Cox
model on (start, stop] rows cut where the weights change, and the robust variance is the sandwich
over subjects (Lin and Wei 1989) with the weights taken as known, as in
\code{survival::finegray} followed by \code{coxph(..., cluster = id)}.
}
}
\section{Standard errors with delayed entry}{

With delayed entry the default is \code{variance = "analytic"}: the exact infinitesimal jackknife of the case weights
(Zhang, Zhang and Fine 2011; Bellach et al. 2020), which includes the estimation of the censoring, entry and all-cause
distributions. \code{"robust"} treats the weights as known and is too small. In the Monte Carlo study of the package
(1000 replications per setting, n = 200 and 500, light and heavy truncation, with and without ties) the ratio of the mean
standard error to the empirical standard deviation was 0.88 to 1.03 for \code{"robust"}, 0.90 to 1.03 for \code{"analytic"}
and 0.95 to 1.04 for \code{"bootstrap"}; the analytic variance was never worse than the robust one but removes only part of the
small-sample shortfall (n = 200: 0.90 to 0.95 against 0.88 to 0.94), so for n below about 300 the bootstrap of the subjects
(\code{variance = "bootstrap"}; Efron and Tibshirani 1993), which re-estimates the weights in every sample, is the most
accurate, at the cost of \code{B} refits. Coverage of 95\% intervals was 92 to 96\% (all three).
}

\section{Interpreting the coefficients}{

\itemize{
  \item The printed effect is the \strong{subdistribution hazard ratio} (sHR, \eqn{e^\beta}). Its
    direction is directly interpretable: \strong{sHR > 1 means a higher cumulative incidence of
    the cause at every time point}, sHR < 1 a lower one, for a one-unit increase of a numeric
    covariate or a factor level against the reference, other covariates fixed.
  \item Its \emph{size} is not a ratio of risks, and it is not the effect on the rate of the
    event among those still event-free (that is the cause-specific HR of \code{\link{csc}}). An
    sHR of 1.5 does not mean a 50\% higher risk. Report absolute risks next to it:
    \code{predict(fit, newdata, times)} gives \eqn{F_1(t \mid x)} (Austin and Fine 2017).
  \item A covariate can raise the cumulative incidence of cause 1 without any effect on its
    cause-specific hazard, only by lowering the hazard of the competing cause (subjects then live
    longer and have more time to experience cause 1). Fitting \code{\link{csc}} as well shows
    which mechanism is at work.
  \item Units, interactions and factors are read as in \code{\link{cox}}: the sHR for \eqn{k}
    units is \eqn{sHR^k}; with \code{a * b} the effect of \code{a} applies at \code{b = 0}.
}
A sentence for a report: \emph{"In a Fine-Gray model, treatment was associated with a lower
cumulative incidence of relapse (sHR 0.72, 95\% CI 0.58 to 0.90); the predicted 5-year
incidence was 24\% with and 31\% without treatment for a 60-year-old patient."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Proportional subdistribution hazards}{the sHR is constant over time. Test it with
    \code{\link{ph_test}(fit)} (score test of Zhou, Fine and Laird 2013, with a residual plot; with delayed
    entry, case weights, strata, clusters, offset, censoring groups or censoring models the same test is
    extended to the estimating equation of the fit, decision of 2026-12-03, ADR-025) or with
    \code{\link{time_effects}(fit)}. Compare \code{plot(fit, newdata)} with the non-parametric \code{\link{aj}} curves of the same groups,
    or fit the model on early and late follow-up separately (\code{\link{cif_plot}} with
    \code{type = "unadjusted"} overlays them).}
  \item{Censoring independent of the event and of the covariates}{the Kaplan-Meier weights assume
    censoring does not depend on the covariates. When it does strongly, results can be biased.}
  \item{Coherence across causes}{Fine-Gray models fitted separately for each cause need not give
    cumulative incidences that sum to at most 1. When predictions for all causes are needed
    together, \code{\link{directcif}} (\code{estimation = "joint"}) models them jointly.}
}
}

\section{Weights, strata, clusters, offset and censoring groups}{

Without delayed entry and without any of these, \code{fg()} uses the fast forward-backward scan and the
robust variance of Fine and Gray (1999) that includes the estimation of the censoring distribution.
With delayed entry, \code{weights}, \code{strata()}, \code{cluster()}, \code{offset()} or
\code{censoring_strata} the model is fitted by the unified estimator: a weighted Cox model
(subjects with a competing event stay in the risk set with weights from the censoring distribution \eqn{G},
the entry distribution \eqn{H} and, for \code{"zhang"}, the all-cause survival, each estimated within
its censoring group and with the case weights), stratified by the model
strata, with the offset added to the linear predictor. The data are not expanded: the weights are products of a function of time and of
the subject, and the sums over the risk sets are running sums, so that the cost grows with \eqn{n \log n}, with delayed entry too.
Without delayed entry the robust variance is the Fine-Gray sandwich with the correction for the
estimated censoring distribution of each group, summed over clusters (checked against the numerical infinitesimal
jackknife of the case weights in the tests). With delayed entry \code{variance = "robust"} is the sandwich of Lin and
Wei (1989) summed over clusters (subjects when there is no \code{cluster()}), \emph{treating the estimated
weights as known}; it can be too small, so the default there is \code{"analytic"}, with \code{"bootstrap"} for small samples (the
bootstrap resamples whole clusters). The baseline of \code{predict()} is the one of x = 0 and offset 0 in
each stratum; the variables of the offset (and of the strata) must be in \code{newdata}. Weights, strata,
clusters and the censoring groups are extensions of the published methods, checked against
\code{survival::finegray} + \code{coxph} and against the identities in the tests.

With \code{censoring = ~ ...} the weight of a subject with a competing event at time \eqn{X_i} is
\eqn{G_i(t-) / G_i(X_i-)} at each later event time \eqn{t}, with \eqn{G_i(t) = \exp\{-e^{z_i\gamma}\Lambda(t)\}} from the Cox model for
the censoring time. These weights are not a product of a function of \eqn{t} and of \eqn{i}, so the estimator
takes longer than the scan. Subjects with a competing event who have the same censoring covariates are taken together: with a categorical covariate
a fit takes about 0.06 s at \eqn{n = 32000}, with a continuous covariate about 0.4 s, and there the time grows with the number of different
values times the number of event times. The standard errors include the estimation of
the censoring coefficients and baseline (an exact first-order expansion; extension of Fine and Gray 1999,
checked against the numerical infinitesimal jackknife of the case weights in the tests, max difference
below \eqn{10^{-9}}). \code{\link{time_effects}} takes such a model and keeps the censoring model in its refits
(Monte Carlo in \code{validation/te_fg_cens/}).
}

\section{Shared frailty for clustered data}{

\code{fg(Event(time, status) ~ x + frailty(id), data)} gives every cluster (hospital, family) a gamma
frailty \eqn{z_c} with mean 1 and variance \eqn{\theta} that multiplies the subdistribution hazard of
all its members, \eqn{\lambda_k(t \mid z_c) = z_c \lambda_{0}(t) \exp(x'\beta)}. Katsahian et al. (2006, eqs. 3, 6
and 7) proposed this weighted risk set with a normal random effect on the log subdistribution hazard; the gamma
frailty and its marginal likelihood (Klein 1992) on that risk set are an extension, validated numerically. The
Fine-Gray rows (subjects with a competing event stay in the risk set with the weight \eqn{G(t)/G(T)}) are
fitted by the marginal likelihood with the Breslow baseline profiled out by the EM fixed point; the result
is a \code{FrailtyFit} (see \code{\link{frailty}}), whose \code{predict()} gives the cumulative incidence:
for a new cluster (\code{frailty = "marginal"}), for the average cluster (\code{"conditional"}) or for an
observed cluster (\code{"cluster"}). \strong{Use it} to estimate the effects within clusters and the
heterogeneity between them; \strong{use \code{cluster(id)} instead} for the population-average
effect with a robust variance. With \code{strata()} every stratum has its own baseline subdistribution hazard and
the strata share one frailty distribution. \code{offset()}, \code{censoring_strata}, \code{censoring}
and case \code{weights} work as in \code{fg()} without frailty (the weighted rows of the core; a
whole-number weight is the number of repetitions of the subject inside its cluster, and a weight that is not a
whole number is an extension through the gamma function). The standard errors come from the profile
pseudo-likelihood and treat the censoring weights as known (\code{variance = "model"}, the default), or from
\code{variance = "bootstrap"}: the clusters are resampled with replacement and the whole fit, weights
included, is repeated (\code{B}, \code{seed}). \code{cluster()} is refused with a message
(a robust variance around a model that already has a cluster term is not available; use the bootstrap).
}

\section{Messages and common problems}{

\describe{
  \item{\code{the Cox model for the censoring time cannot be estimated}}{the data have too few censored subjects for
    the covariates of \code{censoring}, or a covariate separates them: use fewer covariates. Without any censored
    subject the weights are 1 and no model is fitted.}
  \item{\code{WARNING: the fit did NOT converge}}{usually a covariate with no events of the cause
    in one of its levels (separation) or collinear covariates.}
  \item{\code{a linear combination of the other covariates and strata}}{a covariate that is constant within
    the strata (or equal to a stratum indicator) has no effect that can be estimated next to the baseline hazard of every
    stratum; the whole model is refused. Remove the covariate, or the \code{strata()} term.}
  \item{\code{no events of the requested type}}{\code{cause} does not occur in the data; check the
    codes with \code{table(status)}.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
    \code{BIC} (pseudo-likelihood: for description only, \code{anova} stops), \code{nobs}, \code{predict}
    (\code{\link{predict.SurvX}}), \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot}
    (= \code{\link{cif_plot}}), \code{formula}, \code{model.matrix}, \code{update}.}
  \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}}; a warning is given when several Fine-Gray models
    predict cumulative incidences that sum to more than one.}
  \item{Checks of the model}{\code{\link{ph_test}} (test of proportional subdistribution hazards, every fit
    without \code{frailty()}), \code{\link{time_effects}} (time-varying subdistribution effects, every fit).}
  \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}} (g-formula, IPW and AIPTW).}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}},
    \code{\link{model_scan}}.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{with \code{frailty()} several functions are refused, \code{\link{ph_test}}
    among them; see the section on the shared frailty.}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}; 82 simulated and real data sets, up to \eqn{n = 20000}): against
\code{cmprsk::crr} 2.2, coefficients to \eqn{10^{-7}}, the robust variance to \eqn{10^{-9}}
(including heavily tied data) and predicted cumulative incidences (\code{predict.crr}) to
\eqn{2 \times 10^{-8}}; with delayed entry, against \code{survival::finegray} + \code{coxph}, robust
variances to \eqn{2 \times 10^{-7}} and coefficients to \eqn{2 \times 10^{-5}}, where the remaining
difference comes from \code{coxph} stopping before the maximum (its log-likelihood is higher at the
\code{fg()} estimate). In a Monte Carlo study (1000 replications, \eqn{n} = 200, 500, 1000) the
robust standard errors without delayed entry matched the empirical standard deviation (ratio 0.96
to 1.02, coverage 94.0 to 95.6\%). With delayed entry they were 5 to 11\% too small (coverage 91
to 95\%), because the weights are treated as known, as in \pkg{survival}; with small samples and
heavy truncation, interpret the intervals with this in mind. When censoring depends on a covariate (Monte Carlo, 1000 replications,
\eqn{n = 400}, censoring rate \eqn{0.4 e^{0.8 x}}, true coefficient 0.5) the Kaplan-Meier weights gave a mean estimate of 0.427
(coverage 87.5\%) and \code{censoring = ~ x} gave 0.492 (standard error / empirical SD 1.03, coverage 95.8\%); when censoring does not depend on
the covariate both gave 0.507. On \eqn{n = 10000}, \code{fg()} takes
about 0.01 s and \code{crr} about 150 s.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(1)
n <- 400
d <- data.frame(treat = factor(rbinom(n, 1, 0.5), labels = c("control", "new")),
                age = round(rnorm(n, 60, 10)))
t1 <- rexp(n, 0.10 * exp(-0.4 * (d$treat == "new") + 0.02 * (d$age - 60)))   # relapse
t2 <- rexp(n, 0.05 * exp(0.04 * (d$age - 60)))                               # death without relapse
cens <- runif(n, 0, 12)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))   # 0 censored, 1 relapse, 2 death
table(d$status)

## 1. subdistribution hazard ratios for relapse
fit <- fg(Event(time, status) ~ treat + I(age / 10), d, cause = 1)
fit

## 2. absolute risks: cumulative incidence of relapse at 2 and 5 years
nd <- data.frame(treat = c("control", "new"), age = 60)
predict(fit, nd, times = c(2, 5))
plot(fit, newdata = nd, conf.int = FALSE)

## 3. the mechanism: cause-specific hazards of both causes
csc(Event(time, status) ~ treat + I(age / 10), d)

## 4. delayed entry, with bootstrap standard errors
d$entry <- runif(n, 0, 0.3) * d$time
fg(Event(time, status, entry = entry) ~ treat + I(age / 10), d, variance = "bootstrap", B = 50)
}
\references{
\emph{Model, weights and robust variance:}
Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing
  risk. Journal of the American Statistical Association 94:496-509.

\emph{Sandwich variance in general:}
White H (1982). Maximum likelihood estimation of misspecified models. Econometrica 50:1-25.

\emph{Delayed entry:}
Geskus RB (2011). Cause-specific cumulative incidence estimation and the Fine and Gray model under
  both left truncation and right censoring. Biometrics 67:39-49.
Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
  the American Statistical Association 84:1074-1078.

\emph{Bootstrap variance:}
Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall, New York.

\emph{Computation:}
Kawaguchi ES, Shen JI, Suchard MA, Li G (2021). Scalable algorithms for large competing risks
  data. Journal of Computational and Graphical Statistics 30:685-693.

\emph{Interpretation and reporting:}
Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should
  report results on all cause-specific hazards and cumulative incidence functions. Journal of
  Clinical Epidemiology 66:648-653.
Austin PC, Fine JP (2017). Practical recommendations for reporting Fine-Gray model analyses for
  competing risk data. Statistics in Medicine 36:4391-4400.

The references of a particular fit: \code{sx_references(fit)}; all references behind
\code{fg()}: \code{sx_references("fg")}.
}
\seealso{
\code{\link{csc}} (cause-specific hazards), \code{\link{directcif}} (parametric cumulative
incidence), \code{\link{aj}} and \code{\link{gray_test}} (non-parametric), \code{\link{cif_plot}},
\code{\link{predict.SurvX}}, \code{\link{Event}}.
}
