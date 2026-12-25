\name{link_test}
\alias{link_test}
\title{Test of the link of a direct parametric model of the cumulative incidence}
\usage{
link_test(fit, null = c("PH", "PO"))
}
\arguments{
\item{fit}{a \code{\link{directcif}} fit with \code{estimation = "joint"} or \code{"weighted"} in which at least one
cause has \code{link = "GOR"}.}

\item{null}{\code{"PH"} (default; \eqn{\alpha_k = 0}) or \code{"PO"} (\eqn{\alpha_k = 1}).}
}
\value{
An S7 object of class \code{LinkTest} with \code{print}, \code{summary} and \code{as.data.frame}. Its
  \code{table} has one row per tested cause (and a row \code{"all"} for several causes): \code{cause}, \code{alpha}
  (estimate), \code{se}, \code{null} (\eqn{\alpha_0}), \code{df}, \code{wald}, \code{p_wald}, \code{lr},
  \code{p_lr}, \code{score}, \code{p_score}, \code{score_type} (\code{"model"}, \code{"robust"} or \code{NA}),
  \code{converged} (whether the restricted fit converged). Statistics that do not apply are \code{NA}.
}
\description{
Tests whether the generalized odds-rate link of a \code{\link{directcif}} fit can be replaced by proportional
subdistribution hazards (\eqn{\alpha_k = 0}) or by proportional odds (\eqn{\alpha_k = 1}), for every cause whose
\eqn{\alpha_k} was estimated (\code{link = "GOR"}), and for all of them together.
}
\details{
\strong{Use it when} a model was fitted with \code{link = "GOR"} and the question is whether the simpler and more
easily interpreted PH link (subdistribution hazard ratios, as \code{\link{fg}}) or PO link (odds ratios of the
cumulative incidence) describes the data as well.

\strong{Use something else when} the model was fitted with a fixed link (refit it with \code{link = "GOR"} first);
the model is the constrained model of \code{directcif(estimation = "constrained")}, which has no \eqn{\alpha}; the
question is about the baseline family (compare fits with \code{AIC()}); the question is whether the effect of a
covariate changes over time in a semi-parametric model (\code{\link{ph_test}} of an \code{\link{fg}} fit).


In the generalized odds-rate model of Jeong & Fine (2007, eq. 3.5) \eqn{\alpha_k} may take any real value, so
\eqn{\alpha_k = 0} and \eqn{\alpha_k = 1} are interior points of the parameter space and every statistic has a
chi-square distribution with one degree of freedom per tested cause under the null hypothesis (no boundary
correction applies). For each cause with an estimated \eqn{\alpha_k}, and for all such causes together when there
are several, the function reports:
\describe{
  \item{Wald}{\eqn{(\hat\alpha_k - \alpha_0)^2 / \mathrm{var}(\hat\alpha_k)}, the square of \eqn{Z_k} of Jeong &
    Fine (2007, eq. 5.3), with the variance of the fit (model-based, robust, or the \code{"ipcw"} variance of a
    weighted fit); for several causes the quadratic form of Klein & Moeschberger (2003, eq. 8.5.1).}
  \item{Likelihood ratio}{\eqn{2\{\ell(\hat\theta) - \ell(\tilde\theta)\}} with \eqn{\tilde\theta} the fit with
    \eqn{\alpha_k} fixed at \eqn{\alpha_0} (eq. 8.5.2); joint fits with the model-based variance only.}
  \item{Score}{the score of the model with \eqn{\alpha_k} free, evaluated at \eqn{\tilde\theta} (eq. 8.5.3); with a
    robust variance (\code{robust = TRUE} or \code{cluster()}), the robust score test of Lin & Wei (1989, sec. 1),
    with the scores summed within clusters and, for several causes together, the quadratic form of the vector of
    scores (an extension of the one-parameter, independent-subject form of the source, validated numerically and by
    simulation; see section Validation). Joint fits only.}
}
The restricted fit \eqn{\tilde\theta} keeps every other part of the model (baseline families, knots, entry times,
case weights, strata, offsets, time-varying effects, the constraint) and starts from the full estimate.
}
\section{Interpreting}{

A small p-value is evidence against the simpler link for that cause: keep \code{link = "GOR"}, or report the effects
on the scale of the chosen link with this caveat. A large p-value does not prove the simpler link; it says that the
data do not distinguish it from the generalized odds-rate model, and the simpler link may then be preferred for its
interpretation. In large samples the three statistics agree. When they disagree, rely on the likelihood ratio test:
in simulations (section Validation) it kept the 5\% level best, while the model-based score test rejected too often
for a cause with few events (up to 13\% at \eqn{n} = 300 and 11\% at \eqn{n} = 600, 7\% at \eqn{n} = 2000).
}

\section{Assumptions}{

The parametric model with \eqn{\alpha_k} free is correct (for the model-based tests) or at least the estimating
equations are unbiased (robust Wald and score). Subjects (or clusters) are independent. The likelihood ratio test
needs the full likelihood, so it is not given for weighted fits or with a robust variance.
}

\section{Messages}{

\describe{
  \item{"link_test() takes a directcif() fit"}{another object was given.}
  \item{"the constrained model has no link parameter alpha"}{\code{estimation = "constrained"}: compare models with
    \code{AIC()} instead.}
  \item{"no cause of the fit has an estimated alpha"}{refit with \code{link = "GOR"} for the causes to test.}
  \item{"the fit did not converge"}{the estimate of \eqn{\alpha} of a fit that did not converge cannot be tested; try
    another baseline, start values or \code{estimation = "weighted"}.}
  \item{"the fit with alpha fixed ... did not converge"}{a warning: the likelihood ratio and score statistics of that
    row are \code{NA} and the Wald test is still given.}
}
}

\section{Works with}{

\code{\link{directcif}} fits (\code{estimation = "joint"} with any baseline, interval censoring, entry times,
weights, strata, offsets, time-varying effects, robust variance and clusters; \code{estimation = "weighted"}, Wald
test only). Refused: constrained fits, fits without an estimated \eqn{\alpha}, and every other model class.
\code{as.data.frame} returns the table; \code{\link{sx_references}(x)} gives the sources.
}

\section{Validation}{

The Wald statistic equals the square of \eqn{Z_k} computed from \code{coef()} and \code{vcov()}; the likelihood ratio
statistic equals twice the difference of \code{logLik()} of the two fits; the score statistic was compared with a
score and information computed by numerical differentiation of the log-likelihood in independent R code (fourth-order
differences; agreement between \eqn{10^{-6}} and \eqn{2 \times 10^{-4}} relative, the limit of the differences; the robust score to \eqn{10^{-7}}). No other package tests
the link of this model; the likelihood ratio statistic agrees with the likelihood maximised by an independent Python program to
\eqn{5 \times 10^{-12}}. The Wald statistic does not depend on the origin or the unit of a covariate or of time. Size and power were estimated by simulation from the joint model of two causes (1000
replicates per setting, \code{validation/directcif_link_test/mc_size.R}): at the 5\% level the Wald test rejected
3.6 to 6.7\% and the likelihood ratio test 4.3 to 7.7\% under the null for \eqn{n} = 300 to 2000; the model-based
score test 5.5 to 13.3\%, decreasing with \eqn{n}; the robust score test (also with clusters and for both causes together) 0.3 to 5.4\%: conservative at \eqn{n} = 300,
3.9 to 5.4\% at \eqn{n} = 2000.
}

\examples{
## data from the joint model: Gompertz baselines with plateaus, F_1 proportional odds
## (alpha = 1), F_2 proportional subdistribution hazards; the rest never fail
set.seed(1)
n <- 500
x <- rbinom(n, 1, 0.5)
# inverse of u(t) = tau (e^(rho t) - 1) / rho
tm <- function(u, rho, tau) log1p(rho * u / tau) / rho
e1 <- exp(0.6 * x); e2 <- exp(-0.3 * x)
F1inf <- 1 - 1 / (1 + e1 * 0.4 / 0.5); F2inf <- 1 - exp(-e2 * 0.3 / 0.6)
v <- runif(n); c1 <- v < F1inf; c2 <- !c1 & v < F1inf + F2inf
time <- rep(Inf, n)
time[c1] <- tm(v[c1] / ((1 - v[c1]) * e1[c1]), -0.5, 0.4)
time[c2] <- tm(-log1p(-(v[c2] - F1inf[c2])) / e2[c2], -0.6, 0.3)
cens <- runif(n, 0, 8)
d <- data.frame(time = pmin(time, cens), x = x, status = ifelse(time <= cens, ifelse(c1, 1, 2), 0))
fit <- directcif(Event(time, status) ~ x, d, link = "GOR")
link_test(fit)                 # H0: proportional subdistribution hazards
link_test(fit, null = "PO")    # H0: proportional odds
}
\references{
Jeong JH, Fine JP (2007). Parametric regression on cumulative incidence function. Biostatistics 8:184-196.

Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer.

Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American
Statistical Association 84:1074-1078.

Full list: \code{sx_references("link_test")}.
}
\seealso{
\code{\link{directcif}}, \code{\link{fg}}, \code{\link{ph_test}}, \code{\link{aj}}, \code{\link{cum_resid_test}}.
}
