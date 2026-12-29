\name{pseudo_glm}
\alias{pseudo_glm}
\title{Regression on jackknife pseudo-observations}
\usage{
pseudo_glm(
  formula,
  data,
  times,
  cause = 1L,
  type = c("cuminc", "survival", "rmst", "rmtl"),
  link = c("identity", "log", "cloglog", "logit"),
  weights = NULL,
  variance = c("robust", "corrected"),
  max_iter = 100L,
  tol = 1e-12
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ... = cause. The right-hand side may
contain \code{cluster(id)} (the variance sums the scores over clusters; by default over subjects) and \code{offset(v)}.
\code{strata()} and delayed entry are not available.}

\item{data}{a data frame. Rows with missing values are removed.}

\item{times}{one or more positive times. The model has one intercept per time and common effects of the covariates.}

\item{cause}{the cause of interest (default 1); for \code{type = "survival"} and \code{"rmst"} every status above 0 is an event.}

\item{type}{\code{"cuminc"} (default), \code{"survival"}, \code{"rmst"} (restricted mean survival time up to each time) or
\code{"rmtl"} (restricted mean time lost to the cause up to each time).}

\item{link}{\code{"identity"} (default), \code{"log"}, \code{"cloglog"} or \code{"logit"}. The last two need a measure that
lies in (0, 1) (\code{"cuminc"} or \code{"survival"}).}

\item{weights}{non-negative case weights of the estimating equation, one per row of \code{data}. The pseudo-observations
themselves are computed without weights.}

\item{variance}{\code{"robust"} (default): the sandwich variance of Liang and Zeger (1986), scores summed over clusters.
\code{"corrected"}: the plug-in variance of Overgaard, Parner and Pedersen (2017), which adds the second-order term of the
pseudo-observations that the sandwich leaves out; the derivatives of the Aalen-Johansen functional are exact (Taylor arithmetic),
tied times are allowed. Several times, case weights, clusters and the restricted means are extensions of the published single-time form
(checked by simulation); cost proportional to the square of the number of subjects times the number of times.}

\item{max_iter, tol}{iteration limit and relative convergence tolerance of the iteratively reweighted least squares, which take Newton steps near the solution.}
}
\value{
An S7 object of class \code{PseudoGLMFit}: \code{coefficients}, \code{vcov}, the pseudo-observations
  (\code{fit@theta}, one row per subject, one column per time) and the full-sample estimates (\code{fit@estimate}).
  \code{predict()} gives the fitted measure at the fit times.
}
\description{
Fits a generalised linear model for the cumulative incidence, the survival probability, the restricted mean survival time
or the restricted mean time lost at one or several fixed times, by regression on jackknife pseudo-observations
(Andersen, Klein and Rosthoj, 2003; Klein and Andersen, 2005). The pseudo-observation of a subject is
\eqn{n\hat\theta - (n-1)\hat\theta^{(-i)}}{n*theta - (n-1)*theta(-i)}, where \eqn{\hat\theta}{theta} is the Aalen-Johansen
(Kaplan-Meier) estimate and \eqn{\hat\theta^{(-i)}}{theta(-i)} the estimate without subject \eqn{i}; the estimating equation
has an independence working covariance and a constant variance function.

\strong{Use it when} a regression on an absolute measure at fixed times is wanted without a proportional-hazards
assumption and without a model for the censoring distribution, for example the risk difference of a 5-year relapse or the
difference in restricted mean time lost. The censoring must be independent of the covariates (the marginal estimate is
used); with covariate-dependent censoring use \code{\link{cifreg_binom}} with \code{censoring}.

\strong{Use something else when} the effect over the whole follow-up is wanted (\code{\link{fg}}, \code{\link{csc}}), there is
delayed entry (not available here), or a treatment effect standardised over the covariates is wanted
(\code{\link{adjusted_risk}}).
}
\details{
The estimating equation is \eqn{\sum_i x_i\,\mu'(\eta_i)\,(\theta_i - \mu_i) = 0}{sum x_i mu'(eta_i) (theta_i - mu_i) = 0}
with \eqn{\mu_i = g^{-1}(\eta_i)}{mu_i = g^-1(eta_i)}. The sandwich variance of Liang and Zeger is reported to be
conservative for pseudo-observations (Overgaard et al., 2017, 2018); in the Monte Carlo studies of the package (moderate
censoring, constant hazards) no conservative bias was seen. The leave-one-out
estimates are computed exactly in the core (cost proportional to the number of subjects times the number of times), not approximated.
A covariate far from 0 or on a very large or small scale is centred and scaled for the computation; the results are on the scale of the data.
}
\section{Interpreting the coefficients}{

The scale of a coefficient is set by \code{type} and \code{link}:
\tabular{lll}{
  \code{type} \tab \code{link} \tab \eqn{\beta} (or \eqn{e^\beta}) is \cr
  \code{"cuminc"}, \code{"survival"} \tab \code{"identity"} \tab a risk (or survival) difference, in probability units \cr
  \code{"cuminc"}, \code{"survival"} \tab \code{"log"} \tab \eqn{e^\beta}: a risk ratio \cr
  \code{"cuminc"}, \code{"survival"} \tab \code{"logit"} \tab \eqn{e^\beta}: an odds ratio \cr
  \code{"cuminc"} \tab \code{"cloglog"} \tab \eqn{e^\beta}: a ratio of \eqn{-\log(1 - F)}, a subdistribution hazard ratio if
    it is constant \cr
  \code{"rmst"}, \code{"rmtl"} \tab \code{"identity"} \tab a difference in mean time, in the time unit of the data \cr
  \code{"rmst"}, \code{"rmtl"} \tab \code{"log"} \tab \eqn{e^\beta}: a ratio of mean times \cr
}
With several \code{times} each time has its own intercept and the covariate effects are common to all times (an
average effect over the times). A sentence for a report: \emph{"The 5-year risk of relapse was 8.2 percentage points
higher with the marker above the median (95\% CI 2.1 to 14.3; regression on pseudo-observations, identity link)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Censoring independent of the covariates}{the pseudo-observations use the marginal Kaplan-Meier or Aalen-Johansen
    estimate; covariate-dependent censoring biases the coefficients. Check by fitting a Cox model for the censoring time
    (\code{cox(Event(time, status == 0) ~ covariates)}); if it depends on the covariates use \code{\link{cifreg_binom}}
    with \code{censoring}.}
  \item{Correct link and linear predictor}{a wrong link biases the effects; compare links with \code{\link{assess}} at the
    fit times.}
  \item{Common effects over \code{times}}{with several times the effect is assumed the same at every time; add an
    interaction with the time by fitting one time at a time to check.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{times must be one or more positive numbers}}{give the times at which the measure is modelled.}
  \item{\code{link = ... needs a measure in (0, 1)}}{\code{"logit"} and \code{"cloglog"} are for \code{"cuminc"} and
    \code{"survival"}.}
  \item{\code{no event of cause ... up to time ...}}{the measure does not vary up to the largest of \code{times}: choose later times, or
    check \code{cause}.}
  \item{\code{strata() is not available in pseudo_glm()}}{use a covariate.}
  \item{\code{no valid fit was reached}}{the fitted mean left the range of the link (for example a log link with risks
    near 1); use the identity link or fewer covariates.}
  \item{\code{times must be among the times of the fit}}{\code{predict()} gives the measure only at the times of the fit.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{nobs}, \code{predict} (at the
    fit times), \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (forest plot; \code{interval}, \code{reference}, \code{col}, \code{lty}, \code{lwd} and the five texts \code{title}, \code{subtitle},
    \code{xlab}, \code{ylab}, \code{caption} are arguments), \code{formula}, \code{model.matrix}.}
  \item{Prediction performance}{\code{\link{assess}} with \code{times} equal to the fit times.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{logLik}, \code{AIC}, \code{BIC} (no likelihood); \code{residuals} (the
    pseudo-observations are in \code{fit@theta}); \code{\link{cif_data}}, \code{\link{adjusted_risk}}, \code{\link{ph_test}},
    \code{\link{time_effects}}.}
}
}

\section{Validation}{

Against \code{eventglm} 1.4.5: pseudo-observations to \eqn{1.4 \times 10^{-13}}, coefficients to \eqn{2 \times 10^{-13}} and
robust variances to \eqn{10^{-14}} for every link (with the tolerance of \code{eventglm} tightened; at its default it
stops early and the score of its solution is larger); the corrected variance agrees with \code{eventglm} for the cumulative
incidence and, for the survival, SurvX keeps the exact symmetry \eqn{S = 1 - F} that \code{eventglm} does not. Monte Carlo
with known truth: coverage 0.93 to 0.97.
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
n <- 200
d <- data.frame(x = rnorm(n))
t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1); cens <- rexp(n, 0.1)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
fit <- pseudo_glm(Event(time, status) ~ x, d, times = c(2, 4), link = "cloglog")
fit
predict(fit, data.frame(x = c(-1, 1)))
}
\references{
Andersen PK, Klein JP, Rosthoj S (2003). Generalised linear models for correlated pseudo-observations, with applications to
  multi-state models. Biometrika 90:15-27.

Klein JP, Andersen PK (2005). Regression modeling of competing risks data based on pseudovalues of the cumulative incidence
  function. Biometrics 61:223-229.

Overgaard M, Parner ET, Pedersen J (2017). Asymptotic theory of generalized estimating equations based on jack-knife
  pseudo-observations. Annals of Statistics 45:1988-2015.

Liang KY, Zeger SL (1986). Longitudinal data analysis using generalized linear models. Biometrika 73:13-22.

All references: \code{sx_references("pseudo_glm")}.
}
\seealso{
\code{\link{cifreg_binom}}, \code{\link{fg}}, \code{\link{aj}}, \code{\link{estimates}}.
}
