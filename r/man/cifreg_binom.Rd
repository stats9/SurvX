\name{cifreg_binom}
\alias{cifreg_binom}
\title{Direct binomial regression for the cumulative incidence at a fixed time}
\usage{
cifreg_binom(
  formula,
  data,
  time,
  cause = 1L,
  link = c("logit", "cloglog"),
  censoring = NULL,
  censoring_strata = NULL,
  weights = NULL,
  variance = c("analytic", "robust"),
  max_iter = 50L,
  tol = 1e-10
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ... = cause. The right-hand side may
contain \code{cluster(id)} (the variance sums the influence terms over clusters) and \code{offset(v)} (a known term
added to the linear predictor; \code{predict()} needs its variables in \code{newdata}). \code{strata()} and delayed
entry are not available; use \code{censoring_strata} for groups with their own censoring distribution.}

\item{data}{a data frame. Rows with missing values are removed.}

\item{time}{the time (a single positive number) at which the cumulative incidence is modelled.}

\item{cause}{the cause of interest (default 1).}

\item{link}{\code{"logit"} (default; odds ratios) or \code{"cloglog"} (complementary log-log).}

\item{censoring}{a one-sided formula such as \code{~ age + sex}: covariates of a Cox model (Breslow baseline) for the
censoring time. \code{NULL} (default): no covariates (one Breslow baseline per censoring group).}

\item{censoring_strata}{a one-sided formula such as \code{~ site}: groups with their own baseline censoring hazard.}

\item{weights}{non-negative case weights, one per row of \code{data} (zero leaves the row out).}

\item{variance}{\code{"analytic"} (default): the exact first-order variance that includes the estimation of the
censoring model (infinitesimal jackknife); \code{"robust"}: the sandwich variance with the censoring weights taken as known.}

\item{max_iter, tol}{iteration limit and relative convergence tolerance of Newton's method.}
}
\value{
An S7 object of class \code{BinRegFit}: \code{coefficients}, \code{vcov} (as chosen by \code{variance}),
  \code{vcov_robust}, \code{vcov_analytic}, \code{ipcw}, the censoring model (\code{cens_coefficients},
  \code{cens_vcov}) and the fit information. \code{predict()} gives the risk at \code{time} (or the linear predictor with
  \code{type = "lp"}); \code{estimates()} the table of effects; \code{plot()} draws the effects as a forest plot (odds
  ratios for the logit link, on a logarithmic axis; \code{interval}, \code{reference}, \code{col}, \code{lty}, \code{lwd} and the five texts \code{title},
  \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} are arguments); \code{residuals()} gives the influence of each subject
  (\code{"dfbeta"}, \code{"dfbetas"}). \code{logLik()}, \code{AIC()} and \code{BIC()} stop with a message, because an
  estimating equation with estimated weights has no likelihood.
}
\description{
Models the cumulative incidence of one cause at a single time \code{time} directly,
\eqn{P(T \le t, \text{cause} = k \mid x) = \mu(x^\top\beta)}{P(T <= t, cause = k | x) = mu(x'beta)}, with a logit or a
complementary log-log link. Subjects whose status at \code{time} is known receive inverse probability of censoring
weights from a Cox model for the censoring time (Scheike, Zhang and Gerds, 2008); without \code{censoring} the
censoring distribution has no covariates.

\strong{Use it when} the effect of covariates on the \emph{absolute risk at one time} is wanted without a
proportional-hazards assumption over time, for example the odds ratio of a 5-year relapse.

\strong{Use something else when} the effect over the whole follow-up is wanted: \code{\link{fg}} (subdistribution hazard) or
\code{\link{directcif}}; when the risk at several times is to be modelled jointly (\code{\link{pseudo_glm}}); or when the
risk differences or ratios of a treatment, standardised over the covariates, are wanted (\code{\link{adjusted_risk}}).
One fit describes one time; several times need several fits (the coefficients may differ).
}
\details{
The estimating equation is \eqn{\sum_i \omega_i\, g(\eta_i)\,(w_i Y_i - \mu_i)\,x_i = 0}{sum omega_i g(eta_i) (w_i Y_i - mu_i) x_i = 0}
with \eqn{Y_i = 1(T_i \le t, \text{cause}_i = k)}{Y_i = 1(T_i <= t, cause_i = k)} and
\eqn{w_i = K_i / \hat G_i(\min(T_i, t)-)}{w_i = K_i / G_i(min(T_i, t)-)}, where \eqn{K_i = 0} only for subjects censored
before \code{time}, and \eqn{g = 1} for the logit link. The weights multiply the response only, so that every
subject contributes to the equation; a competing event before \code{time} counts as \eqn{Y = 0}. The model contains an
intercept, so that a covariate far from 0 (a calendar year, say) is centred during the fit without a change of the model. The weights are computed in the core and can be inspected in \code{fit@ipcw}. The equation is that of type I
of \code{mets::binreg}; the augmented estimator (type II) is not offered.
}
\section{Interpreting the coefficients}{

\itemize{
  \item With \code{link = "logit"} the printed effect \eqn{e^\beta} is an \strong{odds ratio} of having had the cause by
    \code{time}: OR = 1.8 means the odds \eqn{F/(1 - F)} of a relapse by 5 years are 1.8 times higher per unit of the
    covariate, the other covariates held fixed. When the risk is small (below about 10\%) the odds ratio is close to the
    risk ratio; otherwise it is larger.
  \item With \code{link = "cloglog"}, \eqn{e^\beta} is the ratio of \eqn{-\log(1 - F)} at \code{time}, which equals a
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
  \item{\code{time must be a single positive number}}{give one time; for several times fit one model per time or use
    \code{\link{pseudo_glm}}.}
  \item{\code{no event of cause 1 up to time ...}}{no event of this cause (with a positive weight) is observed by \code{time}: a later time or
    another cause is needed.}
  \item{\code{strata() is not available in cifreg_binom()}}{use \code{censoring_strata = ~ g} for groups with their own
    censoring distribution, or a covariate for the outcome.}
  \item{\code{... it has no likelihood, so logLik(), AIC() and BIC() are not defined}}{the model solves an estimating
    equation; compare models with \code{\link{assess}} instead.}
  \item{No convergence}{a covariate that separates the subjects with and without the event by \code{time}; check a
    cross-table.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{nobs}, \code{predict} (risk
    at \code{time}, or \code{type = "lp"}), \code{residuals} (\code{"dfbeta"}, \code{"dfbetas"}), \code{\link{estimates}},
    \code{as.data.frame}, \code{plot} (forest plot of the effects), \code{formula}, \code{model.matrix}.}
  \item{Prediction performance}{\code{\link{assess}} at \code{times = time} (the model gives no risk at other times).}
  \item{Landmark analysis}{\code{\link{landmark}} with \code{model = "binom"} stacks the data and fits this model.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{logLik}, \code{AIC}, \code{BIC}; \code{\link{cif_data}}, \code{\link{adjusted_risk}},
    \code{\link{ph_test}}, \code{\link{time_effects}} (they need a model of the whole follow-up).}
}
}

\section{Validation}{

Against \code{mets::binreg(type = "I")}, the same estimating equation: coefficients agree to \eqn{3.9 \times 10^{-15}}; standard
errors agree with a censoring model without covariates. With covariates in the censoring model \code{mets} reports the
variance with known weights (SurvX \code{"robust"}), while \code{"analytic"} equals the numerical infinitesimal jackknife with
the censoring model refitted to \eqn{3 \times 10^{-11}}; in a Monte Carlo study (500 replications, \eqn{n} = 500) the ratio
of standard error to empirical SD was 0.96 to 1.05 for \code{"analytic"} and 1.05 to 1.12 for the known-weights form.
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
}
\references{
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
