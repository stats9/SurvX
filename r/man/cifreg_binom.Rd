\name{cifreg_binom}
\alias{cifreg_binom}
\title{Direct binomial regression for the cumulative incidence at fixed times}
\usage{
cifreg_binom(
  formula,
  data,
  time,
  cause = 1L,
  link = c("logit", "cloglog", "log"),
  censoring = NULL,
  censoring_strata = NULL,
  weights = NULL,
  variance = c("analytic", "robust"),
  max_iter = 50L,
  tol = 1e-10,
  exposure = NULL,
  effect = NULL,
  modifiers = NULL,
  constant = TRUE,
  threads = 2L
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ... = cause. The right-hand side may
contain \code{cluster(id)} (the variance sums the influence terms over clusters) and \code{offset(v)} (a known term
added to the linear predictor; \code{predict()} needs its variables in \code{newdata}). \code{strata()} and delayed
entry are not available; use \code{censoring_strata} for groups with their own censoring distribution.
With \code{exposure} the covariates (\code{~ 1}: none) are the adjustment, the exposure is not among them, and \code{offset()} is refused.}

\item{data}{a data frame. Rows with missing values are removed.}

\item{time}{the time (a single positive number) at which the cumulative incidence is modelled; with \code{exposure} one or several increasing times.}

\item{cause}{the cause of interest (default 1). Not used with \code{exposure}, where giving it stops the call.}

\item{link}{\code{"logit"} (default; odds ratios), \code{"cloglog"} (complementary log-log) or \code{"log"} (risk ratios). Not used with
\code{exposure} (see \code{effect}), where giving it stops the call.}

\item{censoring}{a one-sided formula such as \code{~ age + sex}: covariates of a Cox model (Breslow baseline) for the
censoring time. \code{NULL} (default): no covariates (one Breslow baseline per censoring group).}

\item{censoring_strata}{a one-sided formula such as \code{~ site}: groups with their own baseline censoring hazard.}

\item{weights}{non-negative case weights, one per row of \code{data} (zero leaves the row out).}

\item{variance}{\code{"analytic"} (default): the exact first-order variance that includes the estimation of the
censoring model (infinitesimal jackknife); \code{"robust"}: the sandwich variance with the censoring weights taken as known.}

\item{max_iter, tol}{iteration limit and relative convergence tolerance of Newton's method.}

\item{exposure}{the name of a column of \code{data}: the categorical exposure (a factor, text, or a numeric variable with two
values) whose effect on every cause is modelled. The first level is the reference. \code{NULL} (default): the model of one cause.}

\item{effect}{the measure of the effect of the exposure: \code{"RR"} (risk ratio), \code{"OR"} (odds ratio) or \code{"SHR"}
(subdistribution hazard ratio), one for all causes or one for each. \code{NULL} (default): \code{"RR"}. Only with \code{exposure}.}

\item{modifiers}{a one-sided formula such as \code{~ age}: covariates that the effect of the exposure depends on (on the log scale of its
measure). \code{NULL} (default): the effect is the same for all covariate values. Only with \code{exposure}.}

\item{constant}{with several times: \code{TRUE} (default) one effect common to all times, \code{FALSE} one for each time, with tests of
their equality. The adjustment is separate for each time in both cases. \code{FALSE} only with \code{exposure}; no effect with one time.}

\item{threads}{number of threads for the fit with \code{exposure}; the results do not depend on it. No effect without \code{exposure}.}
}
\value{
An S7 object of class \code{BinRegFit}: \code{coefficients}, \code{vcov} (as chosen by \code{variance}),
  \code{vcov_robust}, \code{vcov_analytic}, \code{ipcw}, the censoring model (\code{cens_coefficients},
  \code{cens_vcov}) and the fit information. \code{predict()} gives the risk at \code{time} (or the linear predictor with
  \code{type = "lp"}); \code{estimates()} the table of effects; \code{plot()} draws the effects as a forest plot (odds
  ratios for the logit link, risk ratios for the log link, on a logarithmic axis; \code{interval}, \code{reference}, \code{col}, \code{lty}, \code{lwd} and the five texts \code{title},
  \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} are arguments); \code{residuals()} gives the influence of each subject
  (\code{"dfbeta"}, \code{"dfbetas"}). \code{logLik()}, \code{AIC()} and \code{BIC()} stop with a message, because an
  estimating equation with estimated weights has no likelihood.

  With \code{exposure} an object of class \code{BinRegJointFit} with, besides these, \code{times}, \code{effect}, \code{exposure_levels}, \code{index} (a data frame
  that tells for every coefficient its role, cause, level, modifier and time), \code{events} (events of each cause up to each time),
  \code{constancy} (the Wald tests of \code{constant = FALSE}) and \code{ipcw} with one column per time.
}
\description{
Models the cumulative incidence of one cause at a single time \code{time} directly,
\eqn{P(T \le t, \text{cause} = k \mid x) = \mu(x^\top\beta)}{P(T <= t, cause = k | x) = mu(x'beta)}, with a logit, a
complementary log-log or a log link. Subjects whose status at \code{time} is known receive inverse probability of censoring
weights from a Cox model for the censoring time (Scheike, Zhang and Gerds, 2008); without \code{censoring} the
censoring distribution has no covariates.

With \code{exposure} the cumulative incidences of \strong{all causes} are modelled together, at one or several times, with one
effect of the exposure on every cause: a risk ratio, an odds ratio or a subdistribution hazard ratio (Tanaka and Scheike, 2026).
The fitted risks of the causes always add up to less than 1, and with several times the effects are common to the times or
separate for each.

\strong{Use it when} the effect of covariates on the \emph{absolute risk at one time} is wanted without a
proportional-hazards assumption over time, for example the odds ratio of a 5-year relapse; with \code{exposure} when the effect of
one treatment or exposure on every cause is the question, adjusted for the other covariates.

\strong{Use something else when} the effect over the whole follow-up is wanted: \code{\link{fg}} (subdistribution hazard) or
\code{\link{directcif}}; when the risk at several times is to be modelled jointly (\code{\link{pseudo_glm}}); or when the
risk differences or ratios of a treatment, standardised over the covariates, are wanted (\code{\link{adjusted_risk}}).
Without \code{exposure} one fit describes one time; several times need several fits (the coefficients may differ).
}
\details{
The estimating equation is \eqn{\sum_i \omega_i\, g(\eta_i)\,(w_i Y_i - \mu_i)\,x_i = 0}{sum omega_i g(eta_i) (w_i Y_i - mu_i) x_i = 0}
with \eqn{Y_i = 1(T_i \le t, \text{cause}_i = k)}{Y_i = 1(T_i <= t, cause_i = k)} and
\eqn{w_i = K_i / \hat G_i(\min(T_i, t)-)}{w_i = K_i / G_i(min(T_i, t)-)}, where \eqn{K_i = 0} only for subjects censored
before \code{time}, and \eqn{g = 1} for the logit link and for the log link. The weights multiply the response only, so that every
subject contributes to the equation; a competing event before \code{time} counts as \eqn{Y = 0}. The model contains an
intercept, so that a covariate far from 0 (a calendar year, say) is centred during the fit without a change of the model. The weights are computed in the core and can be inspected in \code{fit@ipcw}. The equation is that of type I
of \code{mets::binreg}; the augmented estimator (type II) is not offered.

With \code{link = "log"} the equation has \eqn{g = 1} (the weight \eqn{1/\mu} in the equation of the article), because the binomial weight \eqn{1/\{\mu(1 - \mu)\}}{1/(mu(1 - mu))}
can have no solution with all risks below 1, above all for common events. The equation used has one, but a fitted risk \eqn{e^\eta} can exceed 1 for subjects with a high risk; the
printed output then says so, and \code{\link{assess}} refuses such predictions. The model with \code{exposure} has risk ratios without this problem.
}
\section{The joint model of all causes}{

Let \eqn{p_{ja}}{p_ja} be the risk of cause \eqn{j} by time \eqn{t} at exposure level \eqn{a} (\eqn{a = 0}: the reference) for a subject with
covariates \eqn{z}, and \eqn{p_{0a} = 1 - \sum_j p_{ja}}{p_0a = 1 - sum_j p_ja}. The model has two parts. The \strong{effects}
\eqn{\theta_{ja} = h_j(p_{ja}) - h_j(p_{j0})}{theta_ja = h_j(p_ja) - h_j(p_j0)}, with \eqn{h_j} the log (\code{"RR"}), logit (\code{"OR"}) or
complementary log-log (\code{"SHR"}) function, are constants, or linear in \code{modifiers}. The \strong{adjustment} is a linear model of
the polytomous log-odds product, \eqn{\sum_a \log p_{ja} - \sum_a \log p_{0a} = z^\top\alpha_j}{sum_a log p_ja - sum_a log p_0a = z'alpha_j}.
For every value of these parameters there is exactly one set of risks, all positive and with a sum below 1 (Theorem 1 of the article), so
that a risk ratio needs no restriction of the covariates. The coefficients \eqn{\alpha}{alpha} (\code{"nuisance"} in the names) describe no risk
of their own and are listed by \code{summary()} only.

The estimating equation is that of the article: the weighted event indicators against the risks, with the derivatives of the risks and the
inverse of their multinomial covariance. It is the gradient of a weighted multinomial log-likelihood, which Newton's method maximises. More than
two causes, several times in one fit (each time has the same weight), effects that are common to the times, clusters, case weights and censoring
models with covariates are extensions of the article; the analytic variance is the infinitesimal jackknife of the whole equation. For
\code{constant = FALSE} Wald tests (each cause, and all) compare the effects at all times with the joint covariance matrix.
}

\section{Interpreting the coefficients}{

\itemize{
  \item With \code{link = "logit"} the printed effect \eqn{e^\beta} is an \strong{odds ratio} of having had the cause by
    \code{time}: OR = 1.8 means the odds \eqn{F/(1 - F)} of a relapse by 5 years are 1.8 times higher per unit of the
    covariate, the other covariates held fixed. When the risk is small (below about 10\%) the odds ratio is close to the
    risk ratio; otherwise it is larger.
  \item With \code{link = "log"} (and with \code{effect = "RR"}) \eqn{e^\beta} is a \strong{risk ratio}: RR = 0.7 means that the risk of the
    cause by \code{time} is 0.7 times that of the reference, at the same values of the other covariates.
  \item With \code{exposure} there is one table for each cause. The effects on the causes belong together: an exposure that lowers the
    risk of one cause can raise that of another because more subjects remain at risk of it. With \code{modifiers} the line of a level is its effect where
    all modifiers are 0 (or at their reference level), and the lines \emph{times} give the factor by which it changes per unit.
  \item With \code{link = "cloglog"} (and with \code{effect = "SHR"}), \eqn{e^\beta} is the ratio of \eqn{-\log(1 - F)} at \code{time}, which equals a
    subdistribution hazard ratio if that ratio is constant up to \code{time}.
  \item The intercept is the log odds (or cloglog) of the risk at \code{time} for a subject with all covariates at 0
    (or at the reference level).
  \item For absolute risks use \code{predict(fit, newdata)}; for a population-average effect of a treatment use
    \code{\link{adjusted_risk}}.
}
A sentence for a report: \emph{"The odds of relapse within 3 years were 1.65 times higher per standard deviation of
the marker (95\% CI 1.30 to 2.10; direct binomial regression with inverse probability of censoring weights)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Correct link at \code{time}}{the model holds at the one time modelled; nothing is assumed about other times.
    Compare the links by the fit of the predicted risks (\code{\link{assess}} at \code{times = time}).}
  \item{Effects constant over the times (\code{exposure} with several times)}{fit \code{constant = FALSE}: the printed Wald tests compare the
    times, and \code{plot()} shows the effects at each.}
  \item{Censoring model}{the inverse probability of censoring weights are right only if censoring is independent of
    the event given the covariates of \code{censoring} (and the censoring groups). Without \code{censoring} the
    censoring must not depend on the covariates. Large weights (see \code{fit@ipcw}) signal a poorly estimated
    censoring distribution near \code{time}.}
  \item{Enough follow-up}{subjects must still be under observation at \code{time}; when most are censored before it
    the weights become large and the estimate unstable.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{time must be a single positive number}}{give one time; for several times fit one model per time, use
    \code{\link{pseudo_glm}}, or give \code{exposure}.}
  \item{\code{no event of cause 1 up to time ... with g = 'b'}}{the effect of this exposure level is infinite: a later time, or fewer levels.}
  \item{\code{exposure ('g') has missing values}}{leave these rows out of \code{data}, or make the missing value a level of its own.}
  \item{\code{no event of cause 1 up to time ...}}{no event of this cause (with a positive weight) is observed by \code{time}: a later time or
    another cause is needed.}
  \item{\code{strata() is not available in cifreg_binom()}}{use \code{censoring_strata = ~ g} for groups with their own
    censoring distribution, or a covariate for the outcome.}
  \item{\code{... it has no likelihood, so logLik(), AIC() and BIC() are not defined}}{the model solves an estimating
    equation; compare models with \code{\link{assess}} instead.}
  \item{No convergence}{a covariate that separates the subjects with and without the event by \code{time}; check a
    cross-table. With \code{exposure}: when few subjects are still at risk at the time, the weighted equation can have no solution (the
    fitted risks run to a sum of 1); use an earlier time, fewer covariates or fewer levels.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{nobs}, \code{predict} (risk
    at \code{time}, or \code{type = "lp"}), \code{residuals} (\code{"dfbeta"}, \code{"dfbetas"}), \code{\link{estimates}},
    \code{as.data.frame}, \code{plot} (forest plot of the effects), \code{formula}, \code{model.matrix}. With \code{exposure}:
    \code{predict(fit, newdata, times, cause, se)} gives the risks of a cause at the times of the fit, one column per time, with
    \code{se = TRUE} a list of risks and standard errors.}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{roc_curve}}, \code{\link{cindex}} and \code{\link{decision_curve}} at the times of
    the fit (the model gives no risk at other times); \code{\link{compare_models}} and \code{\link{model_scan}}
    take it as \code{\link{sx_model}("cifreg_binom")}, fitted at their \code{times}.}
  \item{Adjusted risks}{\code{\link{adjusted_risk}} standardises the risks at the times of the fit over the covariates, with standard errors
    without a bootstrap. \code{\link{sim_study}} compares the coefficients, or the risks at the times of the fit, with the truth. \code{\link{model_guide}}
    proposes the model when subdistribution hazards are not proportional.}
  \item{Landmark analysis}{\code{\link{landmark}} with \code{model = "binom"} stacks the data and fits this model (without \code{exposure}).}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{logLik}, \code{AIC}, \code{BIC}; \code{\link{cif_data}},
    \code{\link{ph_test}}, \code{\link{time_effects}} (they need a model of the whole follow-up).}
}
}

\section{Validation}{

Against \code{mets::binreg(type = "I")}, the same estimating equation: coefficients agree to \eqn{3.9 \times 10^{-15}}; standard
errors agree with a censoring model without covariates. With covariates in the censoring model \code{mets} reports the
variance with known weights (SurvX \code{"robust"}), while \code{"analytic"} equals the numerical infinitesimal jackknife with
the censoring model refitted to \eqn{3 \times 10^{-11}}; in a Monte Carlo study (500 replications, \eqn{n} = 500) the ratio
of standard error to empirical SD was 0.96 to 1.05 for \code{"analytic"} and 1.05 to 1.12 for the known-weights form. The coefficients of the log link agree with \code{glm(family = quasipoisson)} on the weighted response to \eqn{10^{-8}}.

With \code{exposure}: the fitted risks satisfy the definition of the model to \eqn{10^{-13}} and the influence functions equal the numerical
infinitesimal jackknife to a relative \eqn{10^{-10}} (1 to 3 causes, 2 to 4 levels, all measures, 1 to 3 times, clusters, weights, Cox censoring model).
\code{cifmodeling::polyreg()} of the authors solves another equation: the design matrix stands in the place of the derivatives of the risks, and the
censoring weights are Kaplan-Meier estimates. With these two settings independent code reproduces its coefficients to \eqn{1.2 \times 10^{-6}}; with those of
the article it reproduces the coefficients of SurvX to \eqn{10^{-5}}. On the diabetes data of that package the risk ratios are 0.7016 (SurvX) and 0.7029, with
standard errors of the logarithm of 0.107 and 0.109. Monte Carlo study (six designs, 1000 replications, \eqn{n} = 800, 22 effects): the
largest bias is 0.006 on the log scale, the mean standard error divided by the empirical SD is 0.94 to 1.04, the coverage of the 95\% intervals 0.937 to 0.962, and the
size of the 5\% test of constant effects 0.062. No other package has more than two causes, effect modifiers or effects common to several times.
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
set.seed(1)
n <- 400
d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5))
t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1); cens <- rexp(n, 0.15 * exp(0.3 * d$z))
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
fit <- cifreg_binom(Event(time, status) ~ x, d, time = 3, censoring = ~ z)
fit
predict(fit, data.frame(x = c(-1, 1)))
# the effect of a treatment on both causes, risk ratios common to 2 and 4 years, adjusted for x
d$arm <- factor(ifelse(d$z == 1, "new", "old"), levels = c("old", "new"))
both <- cifreg_binom(Event(time, status) ~ x, d, time = c(2, 4), exposure = "arm")
both
predict(both, data.frame(x = 0, arm = c("old", "new")), cause = 2)
}
\references{
Tanaka S, Scheike TH (2026). Estimating effects on cumulative incidence probabilities by direct polytomous regression and
  polytomous log-odds product. Biometrics 82(3):ujag160.

Scheike TH, Zhang MJ, Gerds TA (2008). Predicting cumulative incidence probability by direct binomial regression.
  Biometrika 95:205-220.

Scheike TH, Zhang MJ (2011). Analyzing competing risk data using the R timereg package. Journal of Statistical Software 38(2).

Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.

Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American Statistical
  Association 84:1074-1078.

All references: \code{sx_references("cifreg_binom")}.
}
\seealso{
\code{\link{fg}}, \code{\link{directcif}}, \code{\link{csc}}, \code{\link{estimates}}.
}
