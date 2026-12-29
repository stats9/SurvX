\name{cum_resid_test}
\alias{cum_resid_test}
\title{Cumulative-residual check of a direct parametric model of the cumulative incidence}
\usage{
cum_resid_test(
  fit,
  type = c("time", "covariate", "link", "omnibus"),
  B = 1000L,
  seed = NULL,
  rng = c("R", "core"),
  max_grid = 200L,
  nkeep = 20L,
  max_grid_t = 20L
)
}
\arguments{
\item{fit}{a \code{\link{directcif}} fit with \code{estimation = "joint"} or \code{"weighted"} and exact (not interval-censored) times.}

\item{type}{\code{"time"} (the score process over time, one process per regression coefficient), \code{"covariate"} (the
residuals of each cause cumulated over the values of each continuous covariate, that is a covariate with more than two
distinct values), \code{"link"} (the residuals of each cause cumulated over its linear predictor, offset included) or
\code{"omnibus"} (the residuals cumulated over time and over each continuous covariate).}

\item{B}{number of multiplier realisations (default 1000).}

\item{seed, rng}{whole-number seed and generator, \code{"R"} or \code{"core"}; \code{rng = "core"} needs a seed and leaves
R's generator alone (as \code{\link{aj}}).}

\item{max_grid}{largest number of time points at which the process is evaluated (the distinct event times, all but the
last, thinned to equally spaced order statistics when there are more); default 200.}

\item{nkeep}{number of simulated processes kept for the plot (default 20); it does not change the test.}

\item{max_grid_t}{\code{type = "omnibus"} only: largest number of time points (the event times of the cause, thinned to
equally spaced order statistics, plus the last follow-up time); default 20. For \code{"covariate"}, \code{"link"} and
\code{"omnibus"}, \code{max_grid} is the largest number of covariate values at which the process is evaluated.}
}
\value{
An S7 object of class \code{CumResidTest} with \code{print}, \code{summary}, \code{plot} and
  \code{as.data.frame}. Its \code{table} has, for \code{type = "time"}, one row per regression coefficient and one row
  \code{"all"} per cause with several; for the other types one row per cause and continuous covariate (\code{"link"}: one
  per cause, \code{term} \code{"linear predictor"}): \code{cause}, \code{term}, \code{stat} (the supremum), \code{p}. For
  \code{type = "time"} the slots \code{grid}, \code{observed} (a matrix of the standardised processes) and \code{simulated}
  hold the processes; for the other types \code{observed} is a list with one record per process (\code{cause}, \code{term},
  \code{grid_t}, \code{grid_z}, \code{observed} with the variance of the process as attribute \code{"var"}, and
  \code{simulated}).
}
\description{
Checks a \code{\link{directcif}} fit by cumulative sums of its counting-process residuals. The score process over time
shows whether the effect of a covariate is the same throughout the follow-up; the cumulative residuals over a covariate
or over the linear predictor show whether the functional form is right; the omnibus process combines time and covariate.
The supremum of each process gives a test with the null distribution simulated by zero-mean Gaussian multipliers.
}
\details{
\strong{Use it when} a joint or weighted \code{\link{directcif}} fit is to be checked for effects that change with time
(\code{type = "time"}, one coefficient at a time and all the coefficients of a cause together), for a nonlinear effect
of a continuous covariate (\code{type = "covariate"}), for a linear predictor that does not fit
(\code{type = "link"}), or for either at once (\code{type = "omnibus"}), and a plot of the observed process against
simulated ones is wanted.

\strong{Use something else when} the model is a Fine-Gray model (\code{\link{ph_test}}), the question is whether the
link of the generalized odds rate family is proportional hazards or proportional odds (\code{\link{link_test}}), or the
model is fitted with \code{estimation = "constrained"} (its likelihood has no counting-process residual to cumulate; the
function stops and says so).


The score process of the joint likelihood accumulated to time \eqn{t} is the score of the likelihood of the data censored
administratively at \eqn{t}. The process of the regression coefficients \eqn{\beta} is the efficient score, the score with the part that the
other parameters \eqn{\psi} of the model (baseline, link) explain removed: \eqn{U_\beta(t) - H_{\beta\psi} H_{\psi\psi}^{-1} U_\psi(t)}
(the terms of Lin and Wei 1989, sec. 1), as the score of the Fine-Gray model, in which the baseline is eliminated. The test therefore does not depend on
the origin or the unit of a covariate or of time. Coefficient \eqn{j} has the process \eqn{U_j(t)}, standardised by \eqn{\{I^{-1}_{jj}\}^{1/2}}
(Li et al. 2015, sec. 2.1). Its distribution under the model is approximated by
\eqn{\sum_i W_i(t) V_i} with \eqn{V_i} standard normal (one per cluster when \code{cluster()} is used) and
\eqn{W_i(t) = a_i(t) - J(t) H^{-1} a_i(\infty)}, \eqn{a_i} the subject scores, \eqn{J(t)} the information accumulated to
\eqn{t} and \eqn{H} the information of the fit, with the same part removed. The statistic of a coefficient is \eqn{\sup_t |U_j(t)|}; for a cause it is
\eqn{\sup_t \sum_j |U_j(t)|} over its regression coefficients. The p-value is \eqn{(1 + \#\{b^* \ge b\})/(B + 1)}.
The processes over a covariate or the linear predictor are \eqn{B(z) = \sum_i w_i 1\{x_i \le z\} (N_{ik} - \Lambda_{ik})},
with \eqn{N_{ik}} the indicator that subject \eqn{i} failed from cause \eqn{k}, \eqn{\Lambda_{ik}} the integral, from the
entry time to the end of follow-up, of the cause-specific hazard \eqn{f_k/(1 - \sum_j F_j)} implied by the fit, and
\eqn{x_i} the covariate or the linear predictor; the omnibus process is \eqn{B(t, z)} with the residual cumulated to time
\eqn{t}. Their independent terms are \eqn{W_i(t, z) = w_i 1\{x_i \le z\}\{N_{ik}(t) - \Lambda_{ik}(t)\} + D(t, z)^\top H^{-1} a_i(\infty)},
\eqn{D(t, z)} the derivative of \eqn{B(t, z)} with respect to the parameters; the statistic is \eqn{\sup |B|} over the grid
(no standardisation) and the p-value the same \eqn{(1 + \#\{b^* \ge b\})/(B + 1)}. For the linear predictor the derivative
of the indicator through the estimated coefficients is left out; its expectation is zero under the model (Lin, Wei and Ying
1993). The integral of the hazard has no closed form for two or more causes; it is computed by adaptive Gauss-Legendre
quadrature (a panel and its two halves agree to 1e-8, relative; the sum of the halves is used, whose error is about 1e-12).
For \code{estimation = "weighted"} the process is that of the weighted counting-process likelihood of the fit: the rows of a
subject with a competing event stay in the risk set after the event with the weight \eqn{G(s)/G(T_i)} (or the weights of the
entry models), the residual of a subject is \eqn{v_i\{N_i(t) - \Lambda_i(t)\}} with \eqn{\Lambda = -\log(1 - F)} of the cause
of interest and the rows after \eqn{t} are dropped, the weights being kept as fitted. The independent terms add to
the joint ones the effect of each subject on the estimated censoring and entry weights (the Kaplan-Meier estimates per censoring
group, the Cox models of \code{censoring} and \code{truncation}): the derivative of the process with respect to the case weight
of the subject with every estimated weight recomputed (infinitesimal jackknife of Zhang, Zhang and Fine 2011, appendix B; the
same device as the analytic variance of the fit). A fit made with \code{censoring_grid} is checked with its exact weights, as
its analytic variance. For \code{type = "time"} the terms of the estimated weights are computed in blocks of time points, so a very
large \code{max_grid} costs time rather than memory. The paper treats the semiparametric Fine-Gray model, whose weighted
estimating equation is the one of the weighted fit; its use for the parametric model, joint or weighted, and the efficient score are extensions
(ADR-030, ADR-040) validated numerically and by simulation (section Validation).

\code{plot(x, term, cause, col, lwd, paths, reference, ...)}: \code{paths = FALSE} omits the simulated paths and \code{reference = FALSE}
the zero line; every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it; \code{main} is the earlier name of \code{title}.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting}{

A small p-value says that the cumulative score of the coefficient drifts more than the model allows: its effect is not
constant over time. The plot shows where: a path of the observed process that leaves the cloud of the simulated paths
marks the period. With many coefficients read the row \code{"all"} first. A large p-value does not prove constancy.
For \code{type = "covariate"} and \code{"link"} a small p-value says that the residuals do not average to zero along the
covariate (or the linear predictor): a path that rises and falls marks a nonlinear effect, and the covariate value where it
peaks shows where the fit is worst; adding a transformation of the covariate is the usual remedy. The omnibus process reacts to
either kind of misfit and says less about which; use the other types to locate it. The processes over a covariate are not
defined for a binary or categorical covariate, and for those the function names the situation and stops.
}

\section{Assumptions}{

Independent censoring given the covariates (the joint likelihood is the likelihood of the counting processes of the causes;
the weighted estimator needs the model for the censoring distribution of the fit, groups or Cox model, to be right),
independent subjects or clusters, a correct model otherwise.
}

\section{Messages}{

\describe{
  \item{"cum_resid_test() takes a directcif() fit"}{another object was given; for a Fine-Gray model use \code{ph_test()}.}
  \item{"... is available for estimation = \"joint\" and \"weighted\""}{a constrained fit was given; its likelihood has no
    counting-process residual to cumulate.}
  \item{"the estimated censoring and entry weights could not be differentiated"}{weighted fit: a weight that is zero or
    undefined (for example a competing event after which the censoring distribution has no mass); check the weights of the fit.}
  \item{"the fit did not converge"}{an estimate that is not a solution cannot be checked; see the warning of the fit.}
  \item{"the model has no covariates"}{there is no effect to check.}
  \item{"no coefficient or process of the test has the term", "cause ... was not tested"}{\code{plot()}: \code{term} and \code{cause} are values of the
    table of the test.}
  \item{"interval-censored"}{the process needs exact event times.}
  \item{"no continuous covariate"}{\code{type = "covariate"} or \code{"omnibus"} needs a covariate with more than two
    distinct values; use \code{type = "time"} or \code{"link"}.}
  \item{"cause-specific hazard ... is not defined"}{the fitted incidences of the causes add to 1 or more for some
    subject, so the hazard implied by the model does not exist; as for the score process over time, the function does
    not repair the fit.}
}
}

\section{Works with}{

\code{\link{directcif}} joint and weighted fits with any baseline, link, entry times, case weights, strata, offsets,
time-varying effects and clusters, and, for the weighted fit, censoring groups, a Cox model for the censoring time and
a Cox model for the entry time (\code{censoring_strata}, \code{censoring}, \code{truncation}, \code{entry_weights}).
\code{as.data.frame} returns the table; \code{\link{sx_references}(x)} gives the sources.
}

\section{Validation}{

The independent terms \eqn{W_i(t)} were compared with the numerical infinitesimal jackknife (central differences of the
process of the refitted model with the case weight of one subject changed by \eqn{\pm 10^{-4}}; plain, with entry times and
with clusters): the variances of the processes agree to \eqn{8.4 \times 10^{-10}} relative at worst. Under a correct model
(Gompertz proportional subdistribution hazards for two causes, 1000 data sets of 500 draws) the 5\% test rejected 3.3 and 3.2\%
of the fits for the two causes at \eqn{n} = 100, 4.9 and 3.8\% at \eqn{n} = 300, and 5.8 and 5.8\% at \eqn{n} = 1000 (500 data
sets). Against an effect of the covariate on cause 1 that changes sign with time, it rejected 19, 56 and 99\% for cause 1; the
coefficient of the other cause, whose incidence is correctly specified, was rejected in 4, 6 and 21\% (the misfit of cause 1
reaches the shared likelihood). On the same data the time-covariate test of \code{\link{ph_test}} of a \code{\link{fg}}
fit rejected 68\% against 62\% (200 data sets) at \eqn{n} = 300, with 4.5 and 5.5\% under the null. For the processes over a covariate, over the linear predictor and the omnibus statistic, the independent terms agree with the numerical jackknife to \eqn{1.2 \times 10^{-9}} and the cause-specific hazard integral with \code{integrate()} to \eqn{2 \times 10^{-10}}. With 400 data sets of 100 draws and 300 multiplier draws the 5\% tests rejected 3.0, 2.8 and 3.2\% of the fits for cause 1 (covariate, link, omnibus) and 3.2, 3.2 and 3.0\% for cause 2 under the correct model, so they are slightly conservative at this size; against a quadratic term in the covariate of cause 1 they rejected 18.8, 19.1 and 7.5\% for cause 1 and 3.5, 3.0 and 3.5\% for cause 2.
For the weighted estimator (plain, case weights, entry times with both kinds of entry weights, censoring groups, a Cox model
for the censoring time, Cox models for censoring and entry, clusters, offset; \code{n} = 80, central differences of the refitted
model) the variances of the processes of all four types agree with the jackknife to \eqn{4 \times 10^{-9}} relative at worst;
the observed score process agrees with the central-difference score of weighted rows built independently from the Kaplan-Meier
estimate of the censoring distribution to \eqn{7 \times 10^{-10}} and the residual process over a covariate to \eqn{5 \times 10^{-15}}.
With 300 multiplier draws, \code{type = "covariate"}, \code{"link"} and \code{"omnibus"} of a joint fit rejected 4.5, 4.5 and 5.0\% of
200 data sets of 1000 draws under the correct model for cause 1 (5.4, 5.4 and 3.6\% at \eqn{n} = 300, 500 sets) and, against
the quadratic term, 42, 42 and 19\% at \eqn{n} = 300 and 92, 92 and 75\% at \eqn{n} = 1000. Only the omnibus statistic
detects the time-varying effect (65\% at \eqn{n} = 1000, against 11.5\% for the processes over the covariate). With 1000 further data sets of 1000
draws under the correct model the 5\% tests rejected 5.6, 5.6 and 5.1\% (cause 1) and 5.5, 5.1 and 6.1\% (cause 2) of the fits,
so the earlier 10\% for the omnibus statistic of cause 2 was sampling variation. The cause that is correctly specified
was rejected up to 23\% under the time-varying effect of the other cause at \eqn{n} = 1000: in a joint fit the
misspecified cause shifts the coefficient of the other (limit -0.344 against the true -0.3 at \eqn{n} = 200000, -0.316 under
the null), so that rejection reflects a different estimand and not a fault of the test; to test one cause alone, use the
weighted estimator. The weighted fits (the
cause of interest only) rejected 3.5 to 5.6\% under the null at \eqn{n} = 100, 300 and 1000, and 92\% (covariate, link) and 71\%
(omnibus) against the quadratic term at \eqn{n} = 1000. Elapsed time with 1000 multiplier draws at \eqn{n} = 3000: joint
fit, 0.6 s (covariate), 2.8 s (omnibus); weighted fit, 0.9 s and 3.6 s.
No other package has these tests for a parametric model of the cumulative incidence. \code{mets::gofFG} has the score process over time of the
semiparametric Fine-Gray model: with a weighted fit and a spline baseline, 12 data sets of 500 (6 with an effect that changes with time) gave p-values within
0.05 of each other, 0.17 to 0.96 under the model and below 0.001 otherwise. Without competing events the observed processes agree with an independent
implementation in Python to \eqn{2 \times 10^{-12}} and the p-values within the simulation error.
}

\examples{
set.seed(1)
n <- 300
x <- rnorm(n)
t1 <- rexp(n, 0.2 * exp(0.5 * x)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8)
time <- pmin(t1, t2, cens)
d <- data.frame(time = time, x = x, status = ifelse(time == cens, 0L, ifelse(time == t1, 1L, 2L)))
fit <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH")
cum_resid_test(fit, B = 200, seed = 1, rng = "core")
# functional form of the covariate, link function and all processes together
cum_resid_test(fit, type = "covariate", B = 200, seed = 1, rng = "core")
cum_resid_test(fit, type = "omnibus", B = 200, seed = 1, rng = "core")
# the weighted estimator: the same four processes, with the estimated censoring weights
# accounted for
fw <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH",
                estimation = "weighted")
cum_resid_test(fw, type = "time", B = 200, seed = 1, rng = "core")
}
\references{
Li J, Scheike TH, Zhang MJ (2015). Checking Fine and Gray subdistribution hazards model with cumulative sums of residuals.
Lifetime Data Analysis 21:197-218.

Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American
Statistical Association 84:1074-1078.

Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums of martingale-based residuals. Biometrika
80:557-572.

Full list: \code{sx_references("cum_resid_test")}.
}
\seealso{
\code{\link{directcif}}, \code{\link{link_test}}, \code{\link{ph_test}}.
}
