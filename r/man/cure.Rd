\name{cure}
\alias{cure}
\title{Cure models: survival with a cured fraction}
\usage{
cure(
  formula,
  data,
  cure = NULL,
  baseline = "weibull",
  scale = NULL,
  type = c("mixture", "nonmixture"),
  df = 3L,
  knots = NULL,
  cuts = NULL,
  weights = NULL,
  robust = FALSE,
  init = NULL,
  max_iter = 200L,
  tol = 1e-10
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ latency covariates}, status 0/1;
\code{Event(time, status, entry = entry)} for delayed entry. The right-hand side gives the
covariates of the latency (the timing of the event among those who will have it), and may contain
\code{cluster(id)}: a robust variance with the scores summed within the clusters \code{id}.
\code{strata()}, \code{frailty()}, \code{tt()} and \code{offset()} are not available.}

\item{data}{a data frame. Rows with a missing value in a variable of either formula are removed.}

\item{cure}{one-sided formula with the covariates of the cured fraction, for example
\code{~ age + stage}. \code{NULL} (default) uses the covariates of \code{formula}; \code{~ 1}
gives one cured fraction for everybody. The two sets may differ, overlap or coincide. Ordinary
covariates only (no \code{cluster()}, \code{strata()}, \code{tt()}, \code{frailty()} or
\code{offset()}).}

\item{baseline}{distribution of the latency: \code{"weibull"} (default), \code{"exponential"},
\code{"gompertz"}, \code{"lognormal"}, \code{"loglogistic"}, \code{"gengamma"}, \code{"rp"} or
\code{"pwexp"}, as in \code{\link{parsurv}}.}

\item{scale}{\code{"PH"} or \code{"AFT"} for the latency covariates, as in \code{\link{parsurv}}.}

\item{type}{\code{"mixture"} (default): the population is a mixture of cured subjects and
subjects who will fail. \code{"nonmixture"}: the promotion-time model, in which the cumulative
hazard of the whole population is bounded. See Details.}

\item{df, knots, cuts}{spline and piecewise exponential latencies, as in \code{\link{parsurv}}.}

\item{weights}{optional case weights, one non-negative number per row of \code{data} (for example
frequency or inverse probability weights). With weights that are not frequencies, use
\code{robust = TRUE}.}

\item{robust}{\code{TRUE} for the robust (sandwich) variance of Lin and Wei (1989), with every row its
own cluster. Default \code{FALSE}; set to \code{TRUE} automatically when the formula has
\code{cluster()}.}

\item{init}{optional starting values, in the order of \code{coef(fit)}.}

\item{max_iter, tol}{iteration limit and convergence tolerance.}
}
\value{
An S7 object of class \code{CureFit}. \code{coef(fit)}: the latency coefficients (as in
\code{\link{parsurv}}) followed by those of the cured fraction, named \code{"cure: ..."}. Slots
\code{weights}, \code{cluster} (the \code{cluster()} values), \code{robust} and \code{vcov_model}
(model-based variance) describe the modifiers of the fit.

Methods:
\tabular{ll}{
  \code{print(fit)}, \code{summary(fit)} \tab latency (HR or TR) and cure (odds ratio) tables,
    average cured fraction, \code{Reading:} lines \cr
  \code{\link{estimates}(fit)}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik},
    \code{AIC} \tab extractors \cr
  \code{predict(fit, newdata, times, type)} \tab \code{"survival"} (population),
    \code{"hazard"}, \code{"cumhaz"}, \code{"uncured"} (survival of the uncured) and
    \code{"cured"} (the cured fraction; no \code{times}); \code{se = TRUE} adds delta-method
    standard errors \cr
  \code{plot(fit, ...)} \tab fitted population survival against Kaplan-Meier, with the cured fraction; \code{legend}, \code{reference}
    (the Kaplan-Meier curve; case weights are not used in either curve), \code{cured} (the line at the average cured fraction), \code{times} (positive), \code{col}, \code{lwd}; every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
  \code{residuals(fit, type)} \tab Cox-Snell, martingale, deviance \cr
}
}
\description{
Fits a parametric cure model: a fraction of the population will never have the event (they are
"cured"), and the others have it after a time described by a parametric distribution (the
\emph{latency}). Covariates can act on the cured fraction and on the latency separately. Mixture
(Boag 1949; Berkson and Gage 1952; Farewell 1982) and non-mixture or promotion-time models
(Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999) are available, with delayed entry, case
weights and a robust (sandwich) variance with or without clusters.

\strong{Use it when} the Kaplan-Meier curve levels off at a clearly positive value with long
follow-up (many cancers after curative treatment, recurrence after surgery), and the questions are
"what proportion is cured?" and "when do the others fail?".
\strong{Use something else when} there is no plateau, or follow-up is too short to see one: the
cured fraction is then not identified and the model only extrapolates. Use \code{\link{parsurv}}
or \code{\link{cox}}.
}
\details{
\subsection{The models}{
With \eqn{\pi(z) = \mathrm{expit}(\gamma^\top z)} the cured fraction and \eqn{S_u(t \mid x)} the
survival of the uncured (the latency distribution),
\describe{
  \item{mixture}{\eqn{S(t \mid x, z) = \pi(z) + \{1 - \pi(z)\} S_u(t \mid x)}.}
  \item{non-mixture}{\eqn{S(t \mid x, z) = \pi(z)^{F_u(t \mid x)}} with \eqn{F_u = 1 - S_u}: the
    cumulative hazard \eqn{-\log\pi(z) F_u(t \mid x)} is bounded and the hazard is proportional to
    \eqn{-\log \pi(z)}, as in the promotion time model. In this parametrisation (Lambert et al.
    2007, and \pkg{flexsurvcure}) \eqn{\pi} is again the cured fraction.}
}
In both, \eqn{S(t) \to \pi(z)} as \eqn{t \to \infty}.
}
\subsection{Estimation}{
Maximum likelihood by Newton-Raphson with exact derivatives (those of \code{\link{parsurv}} for
the latency); standard errors from the inverse observed
information. With delayed entry every contribution is divided by \eqn{S(entry \mid x, z)}.
Starting values: the latency fitted to the event times alone, and the logit of the Kaplan-Meier
estimate at the last time for the cured fraction (both weighted when \code{weights} are given).
The likelihood can have several maxima when covariates enter the cured fraction; without \code{init} the
fit is therefore also started with the cure coefficients at -1 and at +1 (standardised covariates, cure
intercept at most -6), and the converged fit with the highest log-likelihood is kept. In samples of 4000
subjects or more these two additional starts are first followed in a subsample of about 2000 subjects (every
\eqn{k}-th in the order of the times); every fit that is kept is a maximum of the likelihood of all subjects.
}
\subsection{Weights and robust variance}{
With \code{weights}, every subject contributes \eqn{w_i} times its log-likelihood; whole-number weights
give the fit of the data with every row repeated \eqn{w_i} times, and a weight of 0 removes the row. The
model-based variance is then that of frequency weights. With \code{robust = TRUE} or \code{cluster()}
the variance is \eqn{A^{-1} B A^{-1}}, with \eqn{A} the observed information and \eqn{B} the sum over
clusters of the outer products of the summed (weighted) score contributions (Lin and Wei 1989, applied
to the cure likelihood in the same way as \code{survival::survreg} applies it to parametric models);
the estimates do not change. \code{fit@vcov_model} keeps the model-based variance. The robust
variance is used by \code{vcov}, \code{confint}, the tables and the standard errors of
\code{predict}. The log-likelihood, \code{AIC} and \code{anova} use the weighted likelihood and
do not use the robust variance.
}
\subsection{Identifiability}{
A cured fraction can be estimated only when follow-up is long enough for the survival curve to
level off, and when the latency distribution is plausible beyond the last events: the estimate of
\eqn{\pi} rests on the plateau (Maller and Zhou 1996; Amico and Van Keilegom 2018).
\code{plot(fit)} compares the fitted population survival with the Kaplan-Meier estimate and marks
the average cured fraction.
}
}
\section{Interpreting the coefficients}{

\describe{
  \item{Cured fraction (\code{cure: ...})}{log odds ratios: \eqn{e^\gamma} is the \strong{odds
    ratio of being cured}. OR 2.0 for a treatment means twice the odds of cure; OR < 1 means less
    cure. \code{predict(fit, newdata, type = "cured")} gives the cured fraction itself.}
  \item{Latency (the covariates of \code{formula})}{hazard ratios (PH) or time ratios (AFT)
    \emph{among the uncured} (mixture model): they say whether those who will have the event have
    it earlier or later, not whether they have it.}
  \item{Non-mixture model}{the latency coefficients describe the timing distribution \eqn{F_u};
    the cure coefficients change both the cured fraction and, proportionally, the hazard of the
    whole population.}
}
A covariate can increase the chance of cure and at the same time shorten the time to the event
among the uncured; report both parts. A sentence for a report: \emph{"In a Weibull mixture cure
model, the estimated cured fraction was 45\% (95\% CI 38 to 52\%) for stage I and 21\% (15 to
28\%) for stage II (odds ratio of cure 0.32); among patients who relapsed, relapse occurred later
with treatment (HR 0.70)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{A plateau exists}{\code{plot(km(...))}: the Kaplan-Meier curve levels off with many
    subjects still at risk; \code{plot(fit)} shows whether the fitted curve follows it.}
  \item{Latency distribution}{compare baselines with \code{AIC()}; the cured fraction can depend
    strongly on the distribution when the plateau is short, so report the sensitivity.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{strata() is not available in cure()}}{give the stratum variable as a covariate of the
    latency and of the cured fraction, or fit \code{cure()} in each stratum.}
  \item{\code{the formula of the cured fraction may contain ordinary covariates only}}{\code{cluster()}
    belongs in the main formula; \code{strata()}, \code{tt()} and \code{frailty()} are not available.}
  \item{\code{every subject has the event}}{without censored subjects there is no information on a cured fraction;
    use \code{\link{parsurv}}.}
  \item{\code{weights must be finite and non-negative} (or numeric, or one per row)}{check the
    vector given to \code{weights}.}
  \item{\code{WARNING: the fit did NOT converge}}{often no plateau (the cured fraction drifts to 0)
    or too few events. Check the Kaplan-Meier curve; try a simpler latency or \code{cure = ~ 1}.}
  \item{\code{a parameter is diverging or drifts on a flat likelihood}}{the likelihood keeps increasing towards a
    cured fraction of 0 or 1, or a covariate effect without limit: these data do not determine it.}
  \item{A cured fraction near 0 or 1 with a huge standard error}{the cured fraction is not
    identified by these data.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
    \code{BIC}, \code{nobs}, \code{predict} (survival of the whole population, of the uncured, and the cure
    probability), \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot}, \code{formula},
    \code{model.matrix}, \code{update}, \code{anova}.}
  \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}: the treatment may be a
    covariate of the latency, of the cured fraction or of both, and the risk is that of the whole
    population, \eqn{1 - S(t \mid x, z)}. With
    \code{cluster()} the bootstrap resamples whole clusters; case weights travel with their rows.}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}}.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{\link{cif_data}} (one event type), \code{\link{ph_test}} and
    \code{\link{time_effects}} (Cox models only).}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}; 62 data sets): the maximised log-likelihood agrees with
\code{flexsurvcure::flexsurvcure} to a relative \eqn{3 \times 10^{-10}} (mixture) and \eqn{3 \times
10^{-8}} (non-mixture), and predicted survival within the tolerance of its optimiser (\eqn{2 \times
10^{-4}}); the log-likelihood also agrees with independent code to \eqn{10^{-12}}. In a Monte Carlo
study (1000 replications, \eqn{n} = 200 to 1000) the 95\% intervals of the cure and latency
parameters covered 93.1 to 96.0\%. On \eqn{n = 10000}, a Weibull mixture cure fit takes about
0.03 s (\code{flexsurvcure}: 2.9 s).
With case weights (non-integer, with and without delayed entry, mixture and non-mixture): the weighted
log-likelihood agrees with independent code to \eqn{4 \times 10^{-16}} (relative), the model-based and the
clustered robust variance with the inverse numerical Hessian and the sandwich built from numerical scores of
that code to \eqn{4 \times 10^{-9}} (relative); whole-number weights give the fit of replicated rows
(\eqn{2 \times 10^{-16}}); \code{flexsurvcure} with the same weights reaches the same or a lower
maximum (differences \eqn{\le 8 \times 10^{-6}}), cured fractions within \eqn{9 \times 10^{-6}}, and is
about 50 to 100 times slower (\eqn{n} = 10000: 0.05 s against 3 s).
With covariates in both parts (Weibull and log-normal, mixture and non-mixture, with delayed entry and with case weights;
\eqn{n} = 500 to 50000), the Python packages \code{lifelines} and \code{survml} give the same coefficients to
\eqn{7 \times 10^{-5}} and standard errors to \eqn{10^{-5}} (the tolerance of their optimisers).
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(6)
n <- 400
d <- data.frame(age = rnorm(n), stage = rbinom(n, 1, 0.5))
cured <- runif(n) < plogis(0.5 - 1.2 * d$stage)                 # stage 1: less cure
t <- ifelse(cured, Inf, rweibull(n, 1.3, 2 * exp(-0.3 * d$age)))
cens <- runif(n, 0, 10)
d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)

## 1. look for a plateau
plot(km(Event(time, status) ~ stage, d))

## 2. mixture cure model: latency depends on age, cure on stage
fit <- cure(Event(time, status) ~ age, d, cure = ~ stage)
fit

## 3. cured fraction by stage, and survival of the uncured
nd <- data.frame(age = 0, stage = 0:1)
predict(fit, nd, type = "cured", se = TRUE)
predict(fit, nd, times = c(1, 3), type = "uncured")
plot(fit)

## 4. non-mixture model for comparison
AIC(fit, cure(Event(time, status) ~ age, d, cure = ~ stage, type = "nonmixture"))

## 5. case weights and standard errors robust to clustering (here: 4 subjects per centre)
d$centre <- rep(1:100, each = 4)
fw <- cure(Event(time, status) ~ age + cluster(centre), d, cure = ~ stage,
           weights = runif(n, 0.5, 1.5))
fw
}
\references{
\emph{Mixture cure model:}
Boag JW (1949). Maximum likelihood estimates of the proportion of patients cured by cancer
  therapy. Journal of the Royal Statistical Society, Series B 11:15-44.
Berkson J, Gage RP (1952). Survival curve for cancer patients following treatment. Journal of the
  American Statistical Association 47:501-515.
Farewell VT (1982). The use of mixture models for the analysis of survival data with long-term
  survivors. Biometrics 38:1041-1046.

\emph{Non-mixture (promotion time) model:}
Yakovlev AY, Tsodikov AD (1996). Stochastic Models of Tumor Latency and Their Biostatistical
  Applications. World Scientific.
Chen MH, Ibrahim JG, Sinha D (1999). A new Bayesian model for survival data with a surviving
  fraction. Journal of the American Statistical Association 94:909-919.
Lambert PC, Thompson JR, Weston CL, Dickman PW (2007). Estimating and modeling the cure fraction
  in population-based cancer survival analysis. Biostatistics 8:576-594.

\emph{Robust variance:}
Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
  the American Statistical Association 84:1074-1078.

\emph{Identifiability and review:}
Maller RA, Zhou X (1996). Survival Analysis with Long-Term Survivors. Wiley.
Amico M, Van Keilegom I (2018). Cure models in survival analysis. Annual Review of Statistics and
  Its Application 5:311-342.

All references: \code{sx_references("cure")}.
}
\seealso{
\code{\link{parsurv}} (the latency distributions), \code{\link{km}} (look for the plateau),
\code{\link{predict.SurvX}}.
}
