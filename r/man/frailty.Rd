\name{frailty}
\alias{frailty}
\alias{FrailtyFit}
\title{Shared gamma frailty models for clustered survival data}
\value{
An S7 object of class \code{FrailtyFit} with \code{print()}, \code{summary()}, \code{coef()}
(\eqn{\beta}; for a parametric baseline also the baseline parameters), \code{vcov()},
\code{logLik()} (marginal; the degrees of freedom include \eqn{\theta}), \code{AIC()},
\code{predict()}, \code{plot()} and \code{as.data.frame(fit, what = c("coefficients",
"frailty"))}. \code{fit@theta}, \code{fit@theta_se} and \code{fit@lrt} hold the frailty variance,
its standard error and the test. \code{plot(fit, which, interval, reference, legend, col, lwd, ...)}: Every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it; \code{main} is the earlier name of \code{title}. The legend sits below the panel.
}
\description{
When subjects come in clusters (patients in hospitals, children in families, teeth in mouths,
recurrent events of one person, twins), members of a cluster share unmeasured factors and their
event times are correlated. A shared frailty model gives every cluster an unobserved factor
\eqn{z_c} that multiplies the hazards of all its members,
\deqn{h_{j}(t \mid z_c) = z_c\, h_0(t) \exp(x_j'\beta),}
with \eqn{z_c} gamma-distributed with mean 1 and variance \eqn{\theta}. Write
\code{+ frailty(id)} in the formula of \code{\link{cox}} (semi-parametric, Breslow baseline) or of
\code{\link{parsurv}} (any parametric family), or of \code{\link{fg}} (the subdistribution hazard of a
cause with competing risks: the weighted risk set of Fine and Gray with a random effect, as in Katsahian et al. 2006,
here with a gamma frailty); this page describes all three.

\strong{Use it when} you want covariate effects within clusters and a measure of how much clusters
differ (\eqn{\theta}), or predictions for a new or for an observed cluster.

\strong{Use something else when} you only need population-average effects with valid standard errors:
\code{cox(... + cluster(id))} or \code{fg(... + cluster(id))} (robust variance) answer that question without a model for
the dependence, and they also accept delayed entry, which a frailty model does not (and case weights, which
\code{cox()} with a frailty does not).
}
\details{
\strong{Likelihood.} The frailties are integrated out: cluster \eqn{c} with \eqn{D_c} events
and \eqn{\Lambda_c = \sum_j H_0(t_j) e^{x_j'\beta}} contributes
\deqn{\prod_j h_j(t_j)^{d_j} \prod_{m=0}^{D_c - 1}(1 + m\theta)\,(1 + \theta\Lambda_c)^{-(1/\theta + D_c)}}
(Clayton 1978; Klein 1992). With a parametric baseline the marginal likelihood is maximised by
Newton-Raphson with exact first and second derivatives. With the Breslow baseline, the baseline
hazard is profiled out by the EM fixed point of Nielsen et al. (1992) and Klein (1992), and the
profile likelihood in \eqn{(\beta, \log\theta)} is maximised by Newton-Raphson; its curvature
gives standard errors of \eqn{\beta} that account for the estimation of \eqn{\theta} (Murphy and
van der Vaart 2000). Ties are handled as in Breslow's method. \code{frailtyEM::emfrail}
maximises the same likelihood; the penalized likelihood of
\code{survival::coxph(... + frailty(id, distribution = "gamma"))} gives close but not identical
values.

\strong{Reading the results.} Hazard ratios are conditional on the frailty: they compare
subjects of the same cluster (or of clusters with equal frailty). The population-average
(marginal) hazard ratio is closer to 1 and changes over time. \eqn{\theta} is printed with its
confidence interval, the likelihood ratio test of \eqn{\theta = 0} (with the half chi-square
distribution of a parameter on the boundary; Self and Liang 1987), Kendall's \eqn{\tau =
\theta/(\theta + 2)} between the event times of two members of a cluster, and the ratio of the
hazards of a cluster at the 75th and at the 25th percentile of the frailty distribution.

\strong{Frailties of the clusters.} Given the data, \eqn{z_c} has a gamma distribution with
shape \eqn{1/\theta + D_c} and rate \eqn{1/\theta + \Lambda_c}; its mean is the empirical Bayes
estimate, shown with a 95\% posterior interval by \code{as.data.frame(fit, what = "frailty")} and
\code{plot(fit)}.

\strong{Prediction.} \code{predict(fit, newdata, times, frailty = )}: \code{"marginal"} (a new
cluster, frailty integrated out: \eqn{(1 + \theta H)^{-1/\theta}}), \code{"conditional"}
(frailty 1, the average cluster: \eqn{e^{-H}}) or \code{"cluster"} (an observed cluster, given
its data: \eqn{\{r_c/(r_c + H)\}^{s_c}}, with the cluster in a column of \code{newdata} named as
in the formula). \code{type = "survival"} or \code{"cumhaz"}.

With \code{fg()} the data are expanded to the weighted Fine-Gray rows (the pooled Kaplan-Meier estimate of the censoring
distribution gives the weights, which are treated as known) and the same marginal likelihood is maximised over the rows;
\code{predict()} then returns the cumulative incidence of the cause (\code{type = "cif"}, the default for such fits), and
the ratios are subdistribution hazard ratios. \code{offset()}, \code{strata()}, case weights, censoring
groups and covariate-dependent censoring models are available there as in \code{fg()} without frailty.

With \code{parsurv()} the frailty model takes case weights (\code{weights}), \code{offset()}, \code{strata()} (an intercept
and shape parameters of its own for every stratum, one frailty distribution) and covariates of the shape parameters
(\code{anc}), in every combination, with the parameters of \code{parsurv()} without frailty. With weights, a row of weight
\eqn{w} adds \eqn{w H} to \eqn{\Lambda_c} and \eqn{w d} to \eqn{D_c}, so that whole-number weights give the fit of
replicated rows (an extension of the likelihood of Klein 1992, validated against replicated rows and an independent
implementation of the weighted likelihood); the posterior frailties use the weighted events, and the column
\code{events} of \code{as.data.frame(fit, what = "frailty")} is the weighted number of events of every cluster (the
column \code{n} counts its rows). \code{predict()}
needs the variables of the offset, the strata and \code{anc} in \code{newdata}.

With \code{strata()} in the formula (\code{cox()} and \code{fg()}) every stratum has its own Breslow baseline hazard and all strata
share one frailty distribution (an extension of the single-baseline EM fixed point, validated against
\code{frailtyEM::emfrail}); \code{predict()} then needs the strata variables in \code{newdata}. With strata the model standard error of a coefficient was 0.8 of the empirical standard deviation in a simulation with 60 clusters of 6 and 0.98 with 240 clusters
(the coverage of its interval was 0.97 with 240). Delayed entry with a frailty is refused: simulations with a known truth (60 to 400 clusters of 6) gave
a coefficient 0.03 to 0.05 too small and a frailty variance between 0.05 too small and 0.13 too large that did not approach the truth when the
number of clusters grew, with an interval covering 0.86 at 400 clusters; the estimator is that of \code{frailtyEM::emfrail} (equal to 1e-7) and the cause
was not isolated. Use \code{fg()} without \code{frailty()} and with \code{cluster()} for delayed entry. Not available with frailty: delayed entry, weights in \code{cox()},
\code{cluster()}, \code{robust = TRUE}, \code{tt()} and interval-censored data.
}
\section{Usage}{

\preformatted{
cox(Event(time, status) ~ x + frailty(id), data)
parsurv(Event(time, status) ~ x + frailty(id), data, baseline = "weibull")
fg(Event(time, status) ~ x + frailty(id), data, cause = 1)
}
}

\section{Interpreting the result}{

\itemize{
  \item The printed hazard ratio (or subdistribution hazard ratio with \code{fg()}) compares two subjects \emph{of the same
    cluster}; it is larger in absolute value than the population-average ratio of \code{cox(... + cluster(id))}.
  \item \eqn{\theta} measures how much the clusters differ: \eqn{\theta = 0.5} means that the hazards of clusters at the
    75th and 25th percentiles of the frailty differ by the printed factor; Kendall's \eqn{\tau} is the rank correlation of
    the event times of two members of a cluster.
  \item The likelihood ratio test of \eqn{\theta = 0} uses the half chi-square distribution (Self and Liang 1987); a small
    p-value means real heterogeneity between clusters.
  \item \code{as.data.frame(fit, what = "frailty")} lists the estimated frailty of every cluster (above 1: a cluster with a
    higher risk than predicted by its covariates), with posterior intervals; small clusters are shrunk towards 1.
}
A sentence for a report: \emph{"Within hospitals, treatment reduced the hazard of death (HR 0.62, 95\% CI 0.48 to 0.80);
the frailty variance was 0.35 (likelihood ratio test p < 0.001), so hospitals differed markedly in baseline risk."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Gamma distribution of the frailty}{the frailty acts multiplicatively and is gamma; other distributions give
    similar coefficients but other \eqn{\theta}. Compare with the robust variance of \code{cluster(id)}.}
  \item{Proportional hazards given the frailty}{check the model without \code{frailty()} with \code{\link{ph_test}} (no
    standard test exists given a frailty).}
  \item{Frailty independent of the covariates and of the cluster size}{as in every random-effects model.}
  \item{Enough clusters}{with few clusters (below about 50) \eqn{\theta} is poorly estimated and with strata the model
    standard errors were too small in simulation (ratio 0.8 at 60 clusters of 6, 0.98 at 240).}
}
}

\section{Messages}{

\describe{
  \item{\code{the frailty variance is at the boundary (0)}}{the data show no heterogeneity
    between clusters; the fit is then the model without frailty.}
  \item{\code{frailty() cannot be combined with delayed entry}, \code{frailty() cannot be combined with weights}}{see the
    reasons in Details; use \code{cluster(id)} with the robust variance.}
  \item{\code{frailty(): at least two clusters are needed}, \code{frailty(): missing cluster identifiers}}{check the
    cluster variable.}
  \item{\code{frailty() cannot be combined with robust = TRUE in parsurv()}}{the frailty is itself the model of the
    dependence; use \code{cluster(id)} without \code{frailty()} for a robust variance.}
  \item{\code{frailty() needs a 0/1 status}}{in \code{cox()} and \code{parsurv()}; with competing risks use \code{fg()}.}
  \item{\code{unknown cluster(s) in newdata}}{\code{predict(frailty = "cluster")} needs clusters of the fit.}
  \item{\code{residuals() are not available for models with frailty()}}{use \code{as.data.frame(fit, what = "frailty")}
    or the residuals of the model without frailty.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik} (marginal),
    \code{AIC}, \code{BIC}, \code{nobs}, \code{predict} (\code{frailty = "marginal"}, \code{"conditional"}, \code{"cluster"}),
    \code{\link{estimates}}, \code{as.data.frame}, \code{plot}, \code{formula}, \code{model.matrix}.}
  \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}.}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{residuals}, \code{\link{ph_test}}, \code{\link{time_effects}} and
    \code{\link{cif_data}} (the curve of a subject depends on the frailty of its cluster; use
    \code{predict(fit, newdata, times, frailty = "marginal")}).}
}
}

\section{Validation}{

\code{cox()} and \code{fg()} with \code{frailty()}, with and without strata, agree with \code{frailtyEM::emfrail} (same
marginal likelihood, tolerances tightened) to \eqn{4 \times 10^{-7}} in the coefficients and \eqn{\theta}; at \eqn{\theta =
0} \code{fg()} with frailty equals \code{survival::finegray} + \code{coxph} (\eqn{3 \times 10^{-15}}). \code{coxph(...
frailty())} maximises a penalised partial likelihood and differs by about \eqn{10^{-4}}. Monte Carlo with known truth
(800 replications, 40 and 100 clusters): SE/SD 0.96 to 1.00, coverage 0.939 to 0.953. SurvX was at least 250 times faster than \code{emfrail} in every design. \code{parsurv()} with
\code{frailty()} (Weibull, 100 to 1600 clusters of 5) agrees with \code{parfm::parfm} to \eqn{7 \times 10^{-5}} in the
parameters, with a log-likelihood equal or higher (by up to \eqn{6 \times 10^{-7}}), and is more than 1000 times faster;
with weights, \code{offset()}, \code{strata()} and \code{anc} (which \code{parfm} does not fit) whole-number weights equal
replicated rows to \eqn{10^{-9}}, an offset equals a fixed coefficient to \eqn{10^{-8}}, and the log-likelihood equals an
independent implementation to \eqn{10^{-12}}.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(3)
C <- 80; m <- 4
id <- rep(seq_len(C), each = m)
z <- rgamma(C, shape = 2, rate = 2)[id]          # frailty variance 0.5
x <- rnorm(C * m); trt <- rbinom(C * m, 1, 0.5)
t <- rweibull(C * m, 1.3, (0.1 * z * exp(0.5 * x - 0.7 * trt))^(-1 / 1.3))
cens <- runif(C * m, 0, 15)
d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x, trt, id)

fc <- cox(Event(time, status) ~ x + trt + frailty(id), data = d)
fc
fw <- parsurv(Event(time, status) ~ x + trt + frailty(id), data = d, baseline = "weibull")
fw
head(as.data.frame(fc, what = "frailty"))
predict(fc, data.frame(x = 0, trt = 0:1), times = c(5, 10), frailty = "marginal")
plot(fc)
}
\references{
Clayton DG (1978). A model for association in bivariate life tables and its application in
  epidemiological studies of familial tendency in chronic disease incidence. Biometrika 65:141-151.

Klein JP (1992). Semiparametric estimation of random effects using the Cox model based on the EM
  algorithm. Biometrics 48:795-806.

Nielsen GG, Gill RD, Andersen PK, Sorensen TIA (1992). A counting process approach to maximum
  likelihood estimation in frailty models. Scandinavian Journal of Statistics 19:25-43.

Murphy SA, van der Vaart AW (2000). On profile likelihood. Journal of the American Statistical
  Association 95:449-465.

Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood
  ratio tests under nonstandard conditions. Journal of the American Statistical Association
  82:605-610.

Duchateau L, Janssen P (2008). The Frailty Model. Springer, New York.

Balan TA, Putter H (2019). frailtyEM: an R package for estimating semiparametric shared frailty
  models. Journal of Statistical Software 90(7):1-29.

Katsahian S, Resche-Rigon M, Chevret S, Porcher R (2006). Analysing multicentre competing risks data with a mixed
  proportional hazards model for the subdistribution. Statistics in Medicine 25:4267-4278.

All references: \code{sx_references("frailty")}.
}
\seealso{
\code{\link{cox}}, \code{\link{parsurv}}; \code{cox(... + cluster(id))} for robust standard errors
without a frailty.
}
