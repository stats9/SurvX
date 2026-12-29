\name{ph_test}
\alias{ph_test}
\title{Test and plot of the proportional hazards assumption}
\usage{
ph_test(fit, transform = c("km", "rank", "identity", "log"))
}
\arguments{
\item{fit}{a model fitted by \code{\link{cox}}, by \code{\link{csc}} with a Cox baseline, or by
\code{\link{fg}} (with any of its terms: delayed entry, case weights, \code{strata()}, \code{cluster()},
\code{offset()}, \code{censoring_strata}, \code{censoring} and \code{truncation}; not with
\code{frailty()}).}

\item{transform}{the function \eqn{g(t)} of time against which a change of the effect is sought:
\code{"km"} (default, one minus the Kaplan-Meier estimate just before \eqn{t}; robust to a few
long times; for \code{fg} the product-limit estimate with the censoring-weighted risk set of the
Fine-Gray model, that is one minus the estimated cumulative incidence; with case weights, censoring and
entry weights it uses the weighted risk set of the fit, all strata together), \code{"rank"} (rank of
\eqn{t} among all observed times, censored included, as in \code{survival::cox.zph}; every subject of
positive weight counts once, whatever its case weight), \code{"identity"} (time itself) or \code{"log"}
(log time; sensitive to early changes).}
}
\value{
An S7 object of class \code{PHTest} with \code{print}, \code{plot} and \code{as.data.frame}
methods. \code{x@table} is a data frame of all tests (cause, term, chi-square, df, p; term
\code{GLOBAL} for the global test); \code{x@tests} has one element per cause (one for a Cox model)
with the table and the scaled Schoenfeld residuals (for \code{fg}: the Schoenfeld-type residuals) used by
the plot. \code{plot(x, var, cause, df, level, interval, reference, points, col, lwd, ...)}: \code{interval = FALSE} omits the limits of the
smooth, \code{reference = FALSE} the dashed line of the constant effect, \code{points = FALSE} the residuals; every text
(\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or
\code{NULL} to remove it (\code{main} is the earlier name of \code{title}).
}
\description{
Tests whether the effect of each covariate of a Cox model is constant over time (proportional
hazards), for every covariate and globally, and plots the estimated time-varying effect. For a
cause-specific Cox model (\code{\link{csc}}) every cause is tested. For a Fine-Gray model
(\code{\link{fg}}) it tests proportional subdistribution hazards with the score test of Zhou, Fine and
Laird (2013); for a Fine-Gray fit with delayed entry, case weights, strata, clusters, an offset, censoring
groups or censoring models the same test is computed on the estimating equation of the fit, with a variance
that includes the estimation of the weights (an extension of the published test, validated numerically).

\strong{Use it when} a \code{\link{cox}}, Cox-baseline \code{\link{csc}} or \code{\link{fg}} model has
been fitted and its hazard ratios (subdistribution hazard ratios for \code{fg}) are to be reported: they
are averages over time when the assumption fails. It belongs after every such fit.

\strong{Use something else when} the change of an effect over time is to be estimated and modelled,
not only tested (\code{\link{time_effects}}); for a Fine-Gray model with \code{frailty()} or a landmark
supermodel (\code{\link{landmark}} with \code{model = "fg"}) test the model without the frailty, or the model
of one landmark window; for parametric models compare the fitted and nonparametric hazards with
\code{\link{hazard_plot}}.
}
\details{
For each covariate the test adds a term \eqn{\gamma_j x_j g(t)} to the model and tests
\eqn{\gamma = 0} by the score test at the fitted \eqn{\hat\beta}: the score is
\eqn{\sum_i g(t_i) r_{ij}} with the Schoenfeld residuals \eqn{r}, and its variance is the efficient
information for \eqn{\gamma} given \eqn{\beta}. The global test uses all covariates together. This
is the test of Grambsch and Therneau (1994) in its exact score form, as computed by
\code{survival::cox.zph} since version 3.0. The risk-set moments follow the ties method of the fit
(Efron or Breslow weights), as in \code{cox.zph}, so the results agree with \pkg{survival} also with
tied event times.

For a Fine-Gray model the extended model has the subdistribution hazard
\eqn{\lambda_{10}(t) \exp\{(\beta + g(t) \theta)' Z\}} (Zhou, Fine and Laird 2013, model 2.1, with
\eqn{D(t) = g(t)} times the columns tested). The score \eqn{U_\theta = \sum_i g(t_i)\{Z_i - \bar Z(t_i)\}}
over the events of interest is evaluated at \eqn{(\hat\beta, \theta = 0)}; its variance
\eqn{A = L \Omega L'}, \eqn{L = [-I_{\theta\beta} I_{\beta\beta}^{-1}, I]}, uses the information
\eqn{I} of the extended model and the robust middle \eqn{\Omega = \sum_i (\eta_i + \psi_i)(\eta_i +
\psi_i)'} of Fine and Gray (1999, sec. 4), which accounts for the estimated censoring distribution;
\eqn{U_\theta' A^{-1} U_\theta} is chi-square with as many degrees of freedom as columns tested. Ties are
handled as in \code{cmprsk::crr} (Breslow). The program of the authors (\pkg{crrSC},
\code{psh.test}) writes the cross term of \eqn{A} as \eqn{-2 I_{\theta\beta} I_{\beta\beta}^{-1}
\Omega_{\beta\theta}}, which is not symmetric; the symmetric \eqn{L \Omega L'} is used here. Both give the
same 1-df tests; the global test differs (see Validation).

\strong{Fine-Gray fits with modifiers (extension, ADR-025).} The published test covers the model of Fine and
Gray (1999) without modifiers. For a fit with delayed entry, case weights, \code{strata()}, \code{offset()},
\code{cluster()}, \code{censoring_strata}, \code{censoring = ~} or \code{truncation = ~} the same statistic is
formed on the estimating equation that the fit solves: \eqn{U_\theta} and \eqn{I} use the weighted risk sets of
the fit (per stratum, with its offset), and \eqn{\Omega} is the sum over clusters of the products of the
derivatives of the extended score with respect to every case weight, including the estimation of the weights,
in the form that \code{fg()} uses for its own standard errors: the Fine and Gray (1999) \eqn{\eta_i + \psi_i}
without delayed entry, the exact infinitesimal jackknife with delayed entry (Zhang, Zhang and Fine 2011;
Bellach et al. 2020), and the corresponding terms of the Cox models for the censoring and entry times
(Scheike, Zhang and Gerds 2008). The variance always includes the estimation of the weights, whatever the
\code{variance} of the fit. One \eqn{g} is used for all strata, as in \code{survival::cox.zph}.

The plot shows the scaled Schoenfeld residuals against \eqn{g(t)} with a natural spline smooth and
its pointwise confidence band. The smooth estimates the time-varying effect \eqn{\beta_j(t)}; a flat
line at \eqn{\hat\beta_j} (dashed) supports proportional hazards. For a Fine-Gray model the plot shows the
Schoenfeld-type residuals \eqn{Z_i - \bar Z(t_i)} of the events of interest (the residuals of
\code{cmprsk::crr}; Fine and Gray 1999, sec. 6; Zhou, Fine and Laird 2013, Figure 3) against \eqn{g(t)}; a
smooth that stays flat around zero (dashed) supports proportional subdistribution hazards.
}
\section{Plot}{

\code{plot(x, var = NULL, cause = 1, df = 4, level = 0.95, col = "#0072B2", xlab = NULL,
ylab = NULL, main = NULL, cex = 0.85, ...)}, with:
\describe{
\item{\code{x}}{the result of \code{ph_test()}.}
\item{\code{var}}{covariates to plot; default all.}
\item{\code{cause}}{the cause to plot for cause-specific models.}
\item{\code{df}}{degrees of freedom of the natural spline that smooths the scaled residuals.}
\item{\code{level}}{confidence level of the pointwise band of the smooth.}
\item{\code{col}}{colour of the smooth.}
\item{\code{xlab, ylab, main}}{axis labels and title.}
\item{\code{cex}}{character expansion.}
\item{\code{...}}{passed to \code{plot.default}.}
}
}

\section{Interpreting the result}{

\itemize{
  \item A small p-value for a covariate means that its hazard ratio (for \code{fg}: its subdistribution
    hazard ratio, the effect on the cumulative incidence) changes over time. The plot
    shows how: a rising smooth means the effect grows (the HR moves up), a falling one that it
    fades. The global test asks whether any covariate violates the assumption.
  \item With large data sets, tiny and clinically irrelevant departures become significant: judge
    the size of the change on the plot, not only the p-value.
  \item What to do when the assumption fails for a covariate: put it in \code{strata()} if its
    effect is not of interest; let its effect change with time with \code{tt()} in
    \code{\link{cox}}, or let \code{\link{time_effects}} compare forms of the change and refit the
    model with them; or report hazard ratios for separate periods of follow-up. Restricted mean
    survival time (\code{\link{rmst}}) needs no proportional hazards.
}
A sentence for a report: \emph{"The proportional hazards assumption was checked with the
Grambsch-Therneau test (global p = 0.41) and plots of scaled Schoenfeld residuals."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{A correct model apart from the time dependence}{a missing covariate or a wrong functional form
    (for example a linear term for a U-shaped effect) can look like a time-varying effect; check the
    form with \code{residuals(fit, type = "martingale")} against the covariate.}
  \item{Choice of \code{transform}}{the test has power against changes that are linear in \eqn{g(t)}; a
    change confined to early follow-up is better seen with \code{"log"}.}
  \item{Enough events}{with few events per covariate the test has little power: a large p-value is then
    no proof of proportional hazards.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{ph_test() takes a model fitted by cox(), csc() with a Cox baseline, or fg()}}{parametric,
    direct and cure models are not tested here; see "Use something else when".}
  \item{\code{ph_test() needs a model with covariates}}{the model has only an \code{offset()}, no coefficients.
    To examine a known linear predictor \code{lp}, fit it as a covariate, \code{~ lp}.}
  \item{\code{the test of proportional subdistribution hazards cannot be computed ...}}{the information
    of the extended model is singular (for example a covariate constant among the events), there is no event
    of the cause, or a censoring model of the fit did not converge when it was re-estimated.}
  \item{\code{all events are at one time}}{a change over time cannot be seen; the test stops. In a \code{csc()} fit the cause is
    left out with a warning (\code{NA} in the table, "Not tested" in the print) and the other causes are tested.}
  \item{\code{the fit did not converge}}{the test is evaluated at the maximum of the likelihood; refit with a larger \code{max_iter}.}
  \item{\code{a coefficient of the model is diverging}}{a warning: a covariate separates events from non-events, so its test
    has no meaning; see the flags in the print of the fit.}
  \item{\code{the Kaplan-Meier estimate falls to 0}}{a warning, with delayed entry: when the only subject at risk has the event the
    estimate stays 0, all later event times have one value on the scale \code{"km"} and the test sees no change after that time
    (\code{survival::cox.zph} gives the same without a message). Use \code{transform = "rank"}.}
  \item{\code{ph_test() is not available for a landmark supermodel}}{test the \code{fg()} model of one
    landmark window instead.}
  \item{\code{transform = "log" needs positive event times}}{an event at time 0; use \code{"km"} or
    \code{"rank"}.}
  \item{\code{ph_test() is not available for models with frailty()}}{test the model without
    \code{frailty()}.}
  \item{\code{ph_test() is not available for a model with time-varying coefficients (tt())}}{the model
    already has a time-varying effect; read it with \code{\link{tt_effect}}.}
}
}

\section{Works with}{

\describe{
  \item{Fits}{\code{\link{cox}} (strata, weights, clusters, entry, offset, Efron or Breslow ties),
    \code{\link{csc}} with a Cox baseline, \code{\link{fg}} with every term it accepts except
    \code{frailty()}, including delayed entry with \code{"zhang"} or \code{"geskus"} weights and the
    censoring and entry models.}
  \item{Generics}{\code{print}, \code{plot} (scaled Schoenfeld residuals with the smooth; Schoenfeld-type
    residuals for \code{fg}),
    \code{as.data.frame}, \code{\link{sx_references}(x)}.}
  \item{Next steps}{\code{\link{time_effects}} on the same fit chooses and fits the form of the change.}
  \item{Refused, with a message}{the regression generics, \code{predict} and the prediction measures: the
    result is a table of tests.}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}), the score statistics agree with \code{survival::cox.zph} for all four
transforms, with and without strata, clusters and ties, to \eqn{10^{-8}} (Efron ties:
\eqn{10^{-14}}). The test does not depend on the origin or the unit of a covariate (means up to 1e8 standard deviations) or of time. In a Monte Carlo study
(1000 replications, \eqn{n} = 200 to 1000) the size at the 5\% level was 4.5 to 5.9\% and identical to
that of \code{cox.zph} on the same data; with crossing hazards the power was 100\%.
For \code{fg} the 1-df statistics agree with \code{crrSC::psh.test} (computed at the same
\eqn{\hat\beta}) to \eqn{10^{-13}} for all four transforms, with and without tied times; the global
statistic agrees to \eqn{10^{-12}} with the symmetric covariance built from the matrices of \pkg{crrSC}
and differs from \code{psh.test} by up to 0.25\% because of its non-symmetric covariance. In a Monte Carlo study under proportional subdistribution hazards (1000
replications, \eqn{n} = 100 and 300) the size of the global test at the 5\% level was 4.0 to 5.2\% for the four
transforms; \code{fg()} with \code{ph_test()} was 27 to 4300 times faster than \code{psh.test} (\eqn{n} = 250 to 2000).
For \code{fg} fits with delayed entry, case weights, strata, an offset, clusters, censoring groups or censoring and
entry models no other implementation exists; the statistic agrees to \eqn{2.4 \times 10^{-10}} (relative) with the one
built from the numerical derivative of the extended score in every case weight, with the weights and their Cox models
re-estimated (15 combinations with delayed entry or a censoring model); without delayed entry the Fine and Gray (1999)
variance it uses is a first-order form, and the two differ by 0.04 to 0.5\%, as for the model without modifiers. In a
Monte Carlo study under proportional subdistribution hazards (1000 replications per case, transform \code{"km"}) the size
at the 5\% level was 4.2 to 6.8\% at \eqn{n} = 300 (the model without modifiers 4.2 to 6.4\%) and 3.3 to 5.9\% at
\eqn{n} = 600 and 1000.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(4)
n <- 300
x <- rbinom(n, 1, 0.5)
t <- rweibull(n, ifelse(x == 1, 0.7, 1.5), 3); cens <- runif(n, 0, 6)   # non-proportional hazards
d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x, z = rnorm(n))

pt <- ph_test(cox(Event(time, status) ~ x + z, d))
pt                       # x violates proportional hazards, z does not
plot(pt, "x")            # the effect of x changes over time
as.data.frame(pt)

# Fine-Gray model: proportional subdistribution hazards
tc <- rexp(n, 0.2)
dc <- data.frame(time = pmin(t, tc, cens), x = x, z = d$z,
                 status = ifelse(cens < pmin(t, tc), 0L, ifelse(t < tc, 1L, 2L)))
pf <- ph_test(fg(Event(time, status) ~ x + z, dc))
pf
plot(pf, "x")
}
\references{
\emph{Test and residual plot:}
Grambsch PM, Therneau TM (1994). Proportional hazards tests and diagnostics based on weighted
  residuals. Biometrika 81:515-526.
Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer,
  Chapter 6.

\emph{Schoenfeld residuals:}
Schoenfeld D (1982). Partial residuals for the proportional hazards regression model.
  Biometrika 69:239-241.

\emph{Fine-Gray model:}
Zhou B, Fine J, Laird G (2013). Goodness-of-fit test for proportional subdistribution hazards
  model. Statistics in Medicine 32:3804-3811.
Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing risk.
  Journal of the American Statistical Association 94:496-509.

\emph{Variance with delayed entry and censoring models (extension):}
Zhang X, Zhang MJ, Fine J (2011). A proportional hazards regression model for the subdistribution with
  right censored and left truncated competing risks data. Statistics in Medicine 30:1933-1951.
Bellach A, Kosorok MR, Gilbert PB, Fine JP (2020). General regression model for the subdistribution of a
  competing risk under left-truncation and right-censoring. Biometrika 107:949-964.
Scheike TH, Zhang MJ, Gerds TA (2008). Predicting cumulative incidence probability by direct binomial
  regression. Biometrika 95:205-220.

All references: \code{sx_references("ph_test")}.
}
\seealso{
\code{\link{cox}} (\code{strata()}, \code{tt()}), \code{\link{fg}}, \code{\link{time_effects}},
\code{\link{residuals.SurvX}}, \code{\link{rmst}}.
}
