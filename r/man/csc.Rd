\name{csc}
\alias{csc}
\title{Cause-specific hazards regression for competing risks}
\usage{
csc(
  formula,
  data,
  ties = c("efron", "breslow"),
  product_limit = TRUE,
  baseline = "cox",
  scale = NULL,
  df = 3L,
  knots = NULL,
  cuts = NULL,
  max_iter = 200L,
  tol = 1e-10,
  robust = FALSE,
  cause_offset = NULL
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ..., K =
cause. The same covariates enter the model of every cause. \code{Event(time, status, entry =
entry)} for delayed entry and, with a Cox baseline, for (start, stop] rows with time-varying
covariates. The right-hand side may contain \code{strata(...)} (a baseline hazard per stratum
for every cause, as in \code{\link{cox}}; with a parametric baseline the stratum indicators enter
the linear predictor and every shape parameter of each cause, as in \code{\link{parsurv}}) and
\code{cluster(id)} (robust variance). \code{offset(v)} adds the known term \eqn{v} to the linear predictor of
every cause, \eqn{\eta_k = x^\top\beta_k + v}, with coefficient 1 (on the log hazard scale for
the Cox baseline and parametric PH models, on the log time scale for parametric AFT models, as in
\code{\link{parsurv}}); \code{predict(fit, newdata)} needs its variables in \code{newdata}. A model without covariates
that has an offset (here or in \code{cause_offset}) estimates only the baselines, for example to recalibrate a published model.}

\item{data}{a data frame. Rows with missing values are removed.}

\item{ties}{Cox baseline: \code{"efron"} (default) or \code{"breslow"}, as in \code{\link{cox}}.}

\item{product_limit}{Cox baseline: how the probability of being free of all events is computed
for the cumulative incidence. \code{TRUE} (default): as a product-limit
\eqn{\prod (1 - d\Lambda)}, as \pkg{riskRegression} does; \code{FALSE}:
\eqn{\exp\{-\sum_k \Lambda_k(t)\}}. The difference is small except with few subjects at risk.}

\item{baseline}{\code{"cox"}, or one of the distributions of \code{\link{parsurv}}
(\code{"exponential"}, \code{"weibull"}, \code{"gompertz"}, \code{"lognormal"},
\code{"loglogistic"}, \code{"gengamma"}, \code{"rp"}, \code{"pwexp"}). A vector gives one
distribution per cause, for example \code{c("weibull", "gompertz")}. Cox and parametric
baselines cannot be mixed.}

\item{scale}{parametric baselines: \code{"PH"} or \code{"AFT"}, one value or one per cause;
default as in \code{\link{parsurv}}. No effect with \code{baseline = "cox"}, but another word is refused.}

\item{df, knots, cuts}{spline (\code{"rp"}) and piecewise exponential (\code{"pwexp"})
baselines, as in \code{\link{parsurv}}; by default knots and cut points are chosen from the
events of each cause. Knots and cut points that are given hold for every cause; a list with one vector per cause is refused.}

\item{max_iter, tol}{iteration limit and convergence tolerance.}

\item{robust}{robust (sandwich) variance of Lin and Wei (1989) for every cause, with the Cox and
the parametric baselines; always used with \code{cluster()}. With a parametric baseline the
model-based variance of each cause stays in \code{fit@models[[k]]@vcov_model}, and the printed
likelihood ratio tests are replaced by the robust Wald tests.}

\item{cause_offset}{offsets that belong to one cause only, a named list of one-sided
formulas, for example \code{list("1" = ~ o1, "2" = ~ log(w))}. The names are cause numbers; a
cause not listed has none. The linear predictor of cause \eqn{k} is
\eqn{x^\top\beta_k + v + u_k}, with \eqn{v} the \code{offset()} terms of the formula (all causes) and \eqn{u_k}
the expression of cause \eqn{k}; the sum is formed in the core. \code{predict(fit, newdata)}
needs all their variables in \code{newdata}, and so do \code{\link{cif_data}} and
\code{\link{cif_plot}} with \code{newdata} (the typical profile uses the mean offset, the marginal
curve the offsets of the sample, \code{type = "unadjusted"} ignores them), and \code{\link{hazard_plot}}.
Available with the Cox and the parametric baselines (with a parametric baseline each cause is
fitted with its own offset by the engine of \code{\link{parsurv}}). \code{\link{time_effects}}
carries the offsets into its refits (Cox baseline).}
}
\value{
With \code{baseline = "cox"}: an S7 object of class \code{CSCFit}; with a parametric baseline:
class \code{ParCSCFit}. In both, \code{fit@models} holds the fit of each cause and \code{fit@K} the
number of causes; \code{coef(fit)} and \code{vcov(fit)} are lists with one element per cause;
\code{logLik()} and \code{AIC()} refer to all causes together.

Methods:
\tabular{ll}{
  \code{print(fit)}, \code{summary(fit)} \tab one table of cause-specific HRs per cause, with
    likelihood ratio tests and \code{Reading:} lines \cr
  \code{\link{estimates}(fit)} \tab all causes in one data frame, with a \code{cause} column \cr
  \code{predict(fit, newdata, times, cause)} \tab cumulative incidence of the cause; parametric
    fits also \code{type = "survival"} (free of all events) and \code{se = TRUE} \cr
  \code{plot(fit)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative incidence
    curves of all causes, with bootstrap (Cox) or delta-method (parametric) intervals \cr
  \code{\link{ph_test}(fit)}, \code{residuals(fit)} \tab checks per cause \cr
  \code{\link{hazard_plot}(fit)} \tab parametric fits: fitted against non-parametric hazards \cr
}
}
\description{
Fits one hazard model per cause, each describing the rate of that cause among subjects still free
of all events, and combines them into the cumulative incidence of every cause. With
\code{baseline = "cox"} (default) each cause gets a Cox model; with a parametric
\code{baseline} each cause gets a parametric hazard model as in \code{\link{parsurv}}.

\strong{Use it when} there are competing events and the question is about the mechanism: how a
covariate changes the rate at which each cause occurs (aetiology), or when absolute risks of all
causes are needed that are coherent (they never add up to more than 1).
\strong{Use something else when}
\itemize{
  \item the effect of covariates on the cumulative incidence of one cause is wanted as a single
    number: \code{\link{fg}} (or \code{\link{directcif}}). Reporting both kinds of model is
    recommended (Latouche et al. 2013);
  \item there is a single event type: \code{\link{cox}} or \code{\link{parsurv}}.
}
}
\details{
\subsection{The model}{
The cause-specific hazard of cause \eqn{k},
\eqn{h_k(t) = \lim P(t \le T < t + dt, \mathrm{cause} = k \mid T \ge t)/dt}, is modelled as
\eqn{h_k(t \mid x) = h_{k0}(t) \exp(\beta_k^\top x)} (Prentice et al. 1978). Each cause is fitted
separately, with the subjects who had another cause censored at their event time: the likelihood
factorises over causes, so this is the maximum likelihood estimate of the joint model, and each
cause-specific Cox model is identical to \code{survival::coxph} on \code{Surv(time, status == k)}.
With a parametric baseline each cause is the model of \code{\link{parsurv}} with the same strata,
offset (shared plus that of the cause) and clusters, fitted to \code{status == k}; a stratum has its
own intercept and shape parameters in every cause, so for a Weibull AFT model cause \eqn{k} equals
\code{survival::survreg(Surv(time, status == k) ~ x + g + strata(g))}.
}
\subsection{Cumulative incidence}{
\deqn{F_k(t \mid x) = \int_0^t S(u- \mid x)\, h_k(u \mid x)\,du, \qquad
      S(t \mid x) = \exp\Big\{-\sum_j \Lambda_j(t \mid x)\Big\}}
(Kalbfleisch and Prentice 2002, Section 8.2). With a Cox baseline this is a sum over event times
with the Breslow baseline hazards (Benichou and Gail 1990), as in \code{riskRegression::CSC}; for
a subject in stratum \eqn{s}, the baseline hazards of that stratum are used. With a parametric
baseline the integral is computed numerically (20-point Gauss-Legendre on a fine partition of the
time axis, refined until the increase of the incidences of all causes over each part equals the decrease of the event-free
probability to \eqn{10^{-11}}{1e-11}), with delta-method standard errors (Hinchliffe and Lambert 2013). Either way the
cumulative incidences of all causes and the event-free probability add up to one.
}
}
\section{Interpreting the coefficients}{

\itemize{
  \item The printed effect for cause \eqn{k} is the \strong{cause-specific hazard ratio}: the
    factor by which a covariate multiplies the rate of cause \eqn{k} \emph{among subjects who are
    still free of every event}. It is read like the HR of \code{\link{cox}}.
  \item A cause-specific HR does not translate into the risk of the cause: a covariate that does
    not change the hazard of cause 1 but lowers that of cause 2 increases the cumulative incidence
    of cause 1 (subjects survive longer to experience it). Look at the effects on \emph{all}
    causes together, and at the predicted cumulative incidences:
    \code{predict(fit, newdata, times, cause)} or \code{plot(fit, newdata)}.
  \item In aetiological questions (does exposure X cause the disease?) the cause-specific HR is the
    quantity of interest; for prognosis (what is the risk of this patient?) the cumulative
    incidence is (Andersen et al. 2012; Latouche et al. 2013).
}
A sentence for a report: \emph{"Treatment reduced the rate of relapse (cause-specific HR 0.65,
95\% CI 0.50 to 0.85) and did not change the rate of death without relapse (HR 1.05, 0.75 to
1.47); the predicted 5-year cumulative incidence of relapse was 22\% versus 31\%."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Proportional cause-specific hazards}{one Cox model per cause: check each with
    \code{ph_test(fit)}, which tests every cause.}
  \item{Parametric baselines}{\code{hazard_plot(fit)} compares the fitted and non-parametric
    cause-specific hazards; \code{AIC()} compares distributions (for all causes together).}
  \item{Independent censoring}{as in \code{\link{cox}}; the competing events themselves are
    not censoring, and need no independence assumption for the cause-specific hazards.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{WARNING: the fit did NOT converge} (for a cause)}{usually a cause with very few
    events, or separation; report that cause with care or merge rare causes.}
  \item{\code{baseline: 'cox' cannot be mixed with parametric distributions}}{choose all Cox or all
    parametric baselines.}
  \item{\code{at least one covariate or an offset() is needed}}{for no covariates use \code{\link{aj}}.}
  \item{\code{cause k: no events of this cause in the data}}{the causes are numbered 1, 2, ... up to the largest status, and one of
    them does not occur; number the causes of the data without a gap.}
  \item{\code{anova: model 1 is not nested in model 2}}{the models differ in the outcome, \code{cause_offset}, strata, ties, scale or
    the knots of a cause; compare such models with \code{AIC()}. With a robust variance \code{anova} warns that the likelihood-ratio
    test ignores the clusters.}
  \item{\code{newdata must contain the variables of the offset of cause k (...)}}{a model with
    \code{offset()} or \code{cause_offset} predicts only for new rows that have every offset variable;
    an offset is never taken as 0 silently.}
  \item{\code{newdata does not have the strata variable(s)} / \code{newdata has strata that are not in the data}}{a
    stratified model predicts only for strata it was fitted to; give the strata variables in \code{newdata}.}
  \item{\code{a linear combination of the other covariates and strata}}{a covariate that is constant within
    the strata (or equal to a stratum indicator) cannot be estimated next to them; the whole model is refused, with the Cox and
    the parametric baselines. Remove the covariate, or the \code{strata()} term.}
  \item{\code{cumulative incidence: ... were limited to 1}}{the Cox models give a hazard increment so large that the
    incidences of the causes together would pass 1; this happens where very few subjects are at risk (the latest event
    times, or the first ones with delayed entry), for subjects with a high predicted risk. The increment is cut so that
    the sum is 1 (an extension; other values are not changed). Such an estimate is not reliable: use earlier times or
    fewer strata, or a parametric \code{baseline}.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint} (one element per cause),
    \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}, \code{predict} (cumulative incidence, \code{\link{predict.SurvX}}),
    \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (= \code{\link{cif_plot}}),
    \code{formula}, \code{model.matrix}, \code{update}, \code{anova}.}
  \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}} (cumulative incidence of every cause for chosen
    covariate values, with intervals).}
  \item{Checks of the model}{\code{\link{ph_test}} and \code{\link{time_effects}} with the Cox baseline (one test per
    cause).}
  \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}},
    \code{\link{model_scan}}.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Offsets}{\code{offset()} and \code{cause_offset} with both baselines are carried by \code{predict},
    \code{\link{cif_data}}, \code{\link{cif_plot}}, \code{\link{hazard_plot}}, \code{residuals},
    \code{\link{adjusted_risk}}, \code{\link{assess}} and \code{\link{cindex}}.}
  \item{Refused, with a message}{\code{ph_test} and \code{time_effects} with a parametric baseline (they need the Cox
    partial likelihood); \code{tt()} and \code{frailty()} terms.}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}; 82 data sets with and without ties, strata and delayed entry): coefficients
agree with \code{survival::coxph} for each cause to \eqn{6 \times 10^{-7}} and variances to
\eqn{4 \times 10^{-10}}; predicted cumulative incidences agree with \code{riskRegression::CSC} to
\eqn{4 \times 10^{-7}} (stratified: \eqn{5 \times 10^{-10}}). In a Monte Carlo study (1000
replications, \eqn{n} = 200 to 1000) the 95\% intervals covered 94.5 to 97.3\%. On
\eqn{n = 10000}, a fit takes about 0.01 s (\code{riskRegression::CSC}: 0.07 s). With a parametric
baseline and \code{offset()} plus \code{cause_offset} (Weibull and log-normal AFT), coefficients,
log-likelihoods and standard errors agree with \code{survival::survreg} fitted per cause with the
offset of that cause to \eqn{10^{-12}}; a zero offset gives results identical to no offset; with
an offset \eqn{x b_0} the cumulative incidence agrees with numerical integration of the Weibull
hazards to \eqn{10^{-6}}. With \code{strata()}, \code{cluster()} and offsets (Weibull AFT, three strata),
coefficients agree with \code{survreg(... ~ x + g + strata(g) + cluster(id))} per cause to
\eqn{4 \times 10^{-9}}, log-likelihoods to \eqn{5 \times 10^{-7}} (SurvX higher) and robust standard
errors to \eqn{10^{-10}} (\eqn{n} up to 100000; SurvX 2.4 to 3.6 times faster than the two
\code{survreg} fits; \code{tests/testthat/test-csc-par-offset.R}).
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(2)
n <- 300
d <- data.frame(treat = rbinom(n, 1, 0.5), age = round(rnorm(n, 60, 10)))
t1 <- rweibull(n, 1.3, 3 * exp(0.4 * d$treat))        # relapse, delayed by treatment
t2 <- rweibull(n, 0.9, 5 * exp(-0.02 * (d$age - 60)))  # death without relapse
cens <- runif(n, 0, 6)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))

## 1. cause-specific Cox models for both causes
fit <- csc(Event(time, status) ~ treat + age, d)
fit

## 2. absolute risk of relapse at 1 and 3 years
nd <- data.frame(treat = 0:1, age = 60)
predict(fit, nd, times = c(1, 3), cause = 1)

## 3. parametric cause-specific hazards, one distribution per cause
fw <- csc(Event(time, status) ~ treat + age, d, baseline = c("weibull", "weibull"))
predict(fw, nd, times = 3, cause = 1, se = TRUE)
AIC(fw, csc(Event(time, status) ~ treat + age, d, baseline = "lognormal"))

## 4. a known effect of age on the rate of death without relapse, as an offset of cause 2
fo <- csc(Event(time, status) ~ treat, d, baseline = "weibull",
          cause_offset = list("2" = ~ -0.02 * (age - 60)))
predict(fo, nd, times = 3, cause = 2)
}
\references{
\emph{Cause-specific hazards:}
Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978). The
  analysis of failure times in the presence of competing risks. Biometrics 34:541-554.
Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed.
  Wiley, Chapter 8.

\emph{Cox models per cause:}
Cox DR (1972). Regression models and life-tables. Journal of the Royal Statistical Society,
  Series B 34:187-220.
Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.
Efron B (1977). The efficiency of Cox's likelihood function for censored data. Journal of the
  American Statistical Association 72:557-565.
Andersen PK, Gill RD (1982). Cox's regression model for counting processes: a large sample study.
  Annals of Statistics 10:1100-1120.
Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
  the American Statistical Association 84:1074-1078.

\emph{Absolute risks:}
Benichou J, Gail MH (1990). Estimates of absolute cause-specific risk in cohort studies.
  Biometrics 46:813-826.
Hinchliffe SR, Lambert PC (2013). Flexible parametric modelling of cause specific hazards to
  estimate cumulative incidence functions. BMC Medical Research Methodology 13:13.

\emph{Parametric models:}
Lawless JF (2003). Statistical Models and Methods for Lifetime Data, 2nd ed. Wiley.

\emph{Interpretation:}
Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should
  report results on all cause-specific hazards and cumulative incidence functions. Journal of
  Clinical Epidemiology 66:648-653.
Andersen PK, Geskus RB, de Witte T, Putter H (2012). Competing risks in epidemiology:
  possibilities and pitfalls. International Journal of Epidemiology 41:861-870.

All references: \code{sx_references("csc")}.
}
\seealso{
\code{\link{fg}} and \code{\link{directcif}} (models for the cumulative incidence),
\code{\link{aj}}, \code{\link{cif_plot}}, \code{\link{cox}}, \code{\link{parsurv}},
\code{\link{predict.SurvX}}.
}
