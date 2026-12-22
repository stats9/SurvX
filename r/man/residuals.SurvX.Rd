\name{residuals.SurvX}
\alias{residuals.SurvX}
\title{Residuals of hazard models}
\value{
a vector with one value per subject, or for Schoenfeld residuals a matrix with one row per event in
  time order (attribute \code{"time"}); for cause-specific models a list with one element per cause.
}
\description{
Martingale, deviance, Cox-Snell and (scaled) Schoenfeld residuals of Cox models, cause-specific
models, parametric models and cure models: \code{residuals(fit, type)}. They are used to check
the functional form of covariates, to find poorly fitted subjects, to check the overall fit and
the proportional hazards assumption.

\strong{Use it when} a fitted hazard model is to be checked: the form of a numeric covariate
(martingale), outlying subjects (deviance), the overall fit (Cox-Snell), influential subjects
(dfbeta) or the time dependence of an effect (Schoenfeld).

\strong{Use something else when} a formal test of proportional hazards is wanted (\code{\link{ph_test}}),
the fit of a parametric distribution is to be seen at once (\code{\link{dist_plot}},
\code{\link{hazard_plot}}), or the model is a direct model of the cumulative incidence
(\code{\link{directcif}}: residuals are not defined; compare \code{predict()} with \code{\link{aj}}).
}
\details{
With \eqn{\hat H_i} the fitted cumulative hazard of subject \eqn{i} at its time (minus that at
entry), the Cox-Snell residual is \eqn{\hat H_i}, the martingale residual
\eqn{M_i = d_i - \hat H_i} and the deviance residual
\eqn{\mathrm{sign}(M_i)\sqrt{-2\{M_i + d_i \log(d_i - M_i)\}}}. Schoenfeld residuals are defined at
every event: the covariate vector minus its risk-weighted mean over the subjects at risk. For Cox
models the cumulative hazard and the means take the form of the ties method of the fit: with Efron
ties a subject who fails at a tied time contributes the Efron-weighted hazard increments, and the
mean is averaged over the Efron terms, exactly as in \pkg{survival} (Therneau and Grambsch 2000,
Section 3.3). The martingale residuals of a Cox model then sum to zero. The scaled residuals are \eqn{\hat\beta + D\,V r}, with \eqn{D} the number of events and
\eqn{V} the covariance matrix of \eqn{\hat\beta}, as in \pkg{survival}; their smoothed trend
against time estimates \eqn{\beta(t)} (Grambsch and Therneau 1994), see \code{\link{ph_test}}.
}
\section{Usage}{

\code{residuals(object, type = c("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas"))}
}

\section{Arguments}{

\describe{
\item{\code{object}}{a model fitted by \code{\link{cox}}, \code{\link{csc}} (Cox or parametric
  baseline), \code{\link{parsurv}} or \code{\link{cure}}.}
\item{\code{type}}{\code{"martingale"} (default), \code{"deviance"}, \code{"coxsnell"},
  \code{"schoenfeld"} or \code{"scaledsch"} (Cox models only), \code{"dfbeta"} or \code{"dfbetas"} (\code{cox}, \code{csc} and
  \code{fg}; for \code{fg} these are the only types, default \code{"dfbeta"}).}
}
}

\section{What each residual is for}{

\describe{
  \item{Martingale}{observed minus expected number of events, between \eqn{-\infty} and 1.
    Plotted against a numeric covariate that is \emph{not} in the model, a smooth curve shows the
    functional form it should have (a straight line: enter it linearly; a threshold or a curve:
    categorise, transform or use a spline) (Therneau, Grambsch and Fleming 1990).}
  \item{Deviance}{a symmetrised martingale residual; values beyond about \eqn{\pm 2.5} point to
    subjects poorly predicted by the model (an early death of a low-risk patient, for example).}
  \item{Cox-Snell}{if the model is correct they behave like a censored sample from the unit
    exponential distribution: \code{\link{dist_plot}(fit)} plots their cumulative hazard, which
    should follow the identity line (Cox and Snell 1968).}
  \item{Schoenfeld and scaled Schoenfeld}{one row per event; their trend over time estimates the
    time-varying effect \eqn{\beta(t)} and is the basis of \code{\link{ph_test}}.}
  \item{dfbeta, dfbetas}{(Cox, cause-specific and Fine-Gray models) one row per subject (per cluster for a Fine-Gray
    model with \code{cluster()}): the first-order change of the coefficients when the row is removed, \eqn{U_i V}
    with \eqn{U_i} the score residual and \eqn{V} the inverse information (Cain and Lange 1984; Reid and Crepeau 1985;
    as \code{survival::residuals.coxph}); \code{"dfbetas"} divides each column by the standard error. For \code{fg()}
    the rows come from the core: with delayed entry the exact infinitesimal jackknife of the case weights (the
    variance \code{"analytic"} is the cross product of its rows); without entry the Fine-Gray score plus the effect of
    the estimated censoring distribution. They include the case weight of the row.}
}
}

\section{Interpreting the result}{

Residuals are read in plots, not one by one: a smooth of the martingale residuals against a covariate
that bends shows a wrong functional form; deviance residuals beyond about \eqn{\pm 2.5} mark subjects
worth checking in the data; a Cox-Snell cumulative hazard far from the identity line shows a poor fit
overall; a dfbeta row comparable to the standard error marks a subject that alone moves a coefficient
(\code{"dfbetas"} above about 1 in absolute value; a common rule of thumb is \eqn{2/\sqrt{n}}).
}

\section{Messages and common problems}{

\describe{
  \item{\code{residuals() are not defined for directcif()}}{a direct model of the cumulative incidence has no
    hazard residuals; use \code{predict()}.}
  \item{\code{residuals() are not available for models with frailty()}}{use
    \code{as.data.frame(fit, what = "frailty")}.}
  \item{\code{residuals() is not defined for the result of km()} (and other estimators)}{residuals belong to
    regression models.}
  \item{\code{'arg' should be one of ...}}{the type is not available for this model (for example
    Schoenfeld residuals of a parametric model).}
}
}

\section{Works with}{

Models of \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}} (dfbeta only), \code{\link{parsurv}},
\code{\link{cure}} and \code{\link{cifreg_binom}} (dfbeta). The Cox-Snell residuals feed
\code{\link{dist_plot}}; the scaled Schoenfeld residuals feed \code{\link{ph_test}}.
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}), martingale, deviance and scaled Schoenfeld residuals of Cox models agree with
\code{survival::residuals.coxph} to \eqn{10^{-8}}, with Efron and Breslow ties, strata and
weights; Efron martingale residuals sum to zero to \eqn{2 \times 10^{-13}}.
}

\examples{
set.seed(1)
n <- 300
d <- data.frame(age = runif(n, 40, 80), x = rbinom(n, 1, 0.5))
t <- rexp(n, 0.05 * exp(0.5 * d$x + 0.002 * (d$age - 60)^2)); cens <- runif(n, 0, 20)
d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)

## functional form of age: martingale residuals of a model without age
f0 <- cox(Event(time, status) ~ x, d)
plot(d$age, residuals(f0), xlab = "age", ylab = "martingale residual")
lines(stats::lowess(d$age, residuals(f0)), lwd = 2)      # U-shaped: age is not linear

## poorly fitted subjects
f1 <- cox(Event(time, status) ~ x + splines::ns(age, 3), d)
which(abs(residuals(f1, "deviance")) > 2.5)

## overall fit: Cox-Snell residuals
dist_plot(f1)
}
\references{
Cox DR, Snell EJ (1968) A general definition of residuals. Journal of the Royal Statistical Society,
  Series B 30:248-275.

Schoenfeld D (1982) Partial residuals for the proportional hazards regression model. Biometrika
  69:239-241.

Therneau TM, Grambsch PM, Fleming TR (1990) Martingale-based residuals for survival models.
  Biometrika 77:147-160.

Grambsch PM, Therneau TM (1994) Proportional hazards tests and diagnostics based on weighted
  residuals. Biometrika 81:515-526.

All references: \code{sx_references("residuals")}.
}
\seealso{
\code{\link{ph_test}}, \code{\link{dist_plot}}, \code{\link{cox}}, \code{\link{parsurv}}.
}
