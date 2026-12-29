\name{sim_study}
\alias{sim_study}
\title{Run a simulation study: scenarios of sim_surv() against estimation methods}
\usage{
sim_study(
  scenarios,
  methods,
  nrep,
  targets = "coef",
  times = NULL,
  truth_at = NULL,
  truth = NULL,
  cause = 1L,
  alpha = 0.05,
  level = 0.95,
  seed = NULL,
  rng = c("R", "core"),
  workers = 1L,
  progress = FALSE,
  file = NULL,
  on_error = c("record", "stop")
)
}
\arguments{
\item{scenarios}{the data-generating mechanisms: a named list of argument lists of \code{sim_surv()} (each with \code{causes}),
the result of \code{expand_scenarios()}, a data frame with one row per scenario, or one argument list. \code{seed} and \code{rng}
must not be set in a scenario.}

\item{methods}{a named list. An element is a list with \code{fit}, the name of a function of the package (\code{"cox"},
\code{"fg"}, \code{"csc"}, \code{"parsurv"}, \code{"directcif"}, \code{"cure"}, \code{"turnbull"}, \code{"km"}, \code{"aj"},
\code{"cifreg_binom"}, \code{"pseudo_glm"}, \code{"rmst"}, \code{"logrank_test"}, \code{"gray_test"}), and its arguments (tests:
\code{group} and \code{strata} name columns of the data); or a function of the data frame that returns \code{term},
\code{estimate} and optionally \code{se}, \code{lower}, \code{upper}, \code{p}, \code{truth}, \code{null} and \code{converged}.}

\item{nrep}{the number of replicates per scenario.}

\item{targets}{what is compared: any of \code{"coef"} (coefficients, with standard errors; of the cause \code{cause} for
\code{csc}), \code{"survival"}, \code{"cif"} (at the times and covariate rows of the truth), \code{"rmst"} (\code{parsurv} and
\code{rmst}), \code{"test"} and \code{"loglik"}, or functions of the fit and the truth that return the elements listed for a
user method. A target that a method does not estimate is left out for it, with a warning when the method gives none of the targets or no method gives the target; a study
in which no method gives any target stops before it starts. The argument does not act on user methods.}

\item{times, truth_at}{the times and covariate rows of the truth, given to every scenario that does not set its own.}

\item{truth}{the true values of coefficients or user terms: a named vector, a list of named vectors by scenario name, or a
function of the \code{sim_surv()} result. By default the truth of a coefficient is the coefficient of the generator when the
fitted model is on the same scale (proportional cause-specific hazards for \code{cox} and \code{csc}; proportional
subdistribution hazard for \code{fg}; the same family and scale for \code{parsurv}), without time-varying effects, frailty or
cure; otherwise it is missing and no bias is reported.}

\item{cause}{the cause of interest of competing-risks methods and targets.}

\item{alpha}{the level at which a p-value counts as a rejection.}

\item{level}{the level of the intervals.}

\item{seed, rng}{the seed of the study and the generator (see \code{\link{sim_surv}}). The seed of replicate \code{b} depends on
\code{seed} and \code{b} only, so that all scenarios use the same random numbers and a study can be extended by a larger
\code{nrep}.}

\item{workers}{the number of parallel R processes. The workers attach the packages that are attached in the session; objects of the
workspace are not copied to them, so with more than one worker the functions of a method or a scenario must not use such objects.}

\item{progress}{report the number of replicates run.}

\item{file}{a file in which the results are saved as the study runs. A later call with the same study continues from it.}

\item{on_error}{\code{"record"} (default): a failed fit is a row with its message; \code{"stop"}: the study stops.}
}
\value{
An object of class \code{SurvXSimStudy} with slots \code{results} (one row per scenario, method, replicate, target and
term: \code{estimate}, \code{se}, \code{lower}, \code{upper}, \code{p}, \code{truth}, \code{converged}, \code{seconds},
\code{error}), \code{summary} (one row per scenario, method, target and term: \code{nsim}, \code{mean_estimate}, \code{bias},
\code{relative_bias}, \code{empirical_se}, \code{mse}, \code{rmse}, \code{mean_model_se}, \code{model_se_error_pct},
\code{coverage}, \code{be_coverage} (bias-eliminated), \code{rejection}, each with its \code{_mcse}, and \code{failures},
\code{converged}, \code{time_mean}, \code{time_min} in seconds) and \code{settings}. Methods: \code{print()},
\code{summary()} (the table of measures, with the failure messages in the attribute \code{"failures"}), \code{as.data.frame()}
(the replicate results), \code{plot()} and \code{autoplot()} with \code{type = "bias"}, \code{"coverage"}, \code{"rejection"} or
\code{"time"}, \code{target}, \code{term} and the texts \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} (a string
replaces the default text, \code{NULL} removes it) and \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer.
}
\description{
\code{sim_study()} generates data with \code{\link{sim_surv}} for every scenario and replicate, applies every method to them and
compares the estimates with the truth of the generator. The performance measures and their Monte Carlo standard errors are those
of Morris, White and Crowther (2019, Table 6).
}
\details{
\strong{Use it when} the bias, precision, coverage, error rate, power or run time of estimators or tests is wanted under data
whose truth is known.

\strong{Use something else when} one data set is wanted (\code{\link{sim_surv}}), a description of how it was made
(\code{\link{sim_describe}}), new outcomes from a fitted model (\code{\link{simulate_fit}}) or the sample size of a trial by
formula (\code{\link{sample_size_surv}}).
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

\code{bias} is the mean of estimate minus truth on the scale of the term (a coefficient on the log scale, a probability for
survival). A bias smaller than about two Monte Carlo standard errors (\code{bias_mcse}) is not distinguishable from zero with
this number of replicates. \code{coverage} 0.95 with \code{coverage_mcse} 0.007 (1000 replicates) agrees with 95\% intervals.
\code{rejection} is the type I error when the truth is the null hypothesis and the power otherwise. In the figures the bars are
95\% Monte Carlo intervals and the dashed line is zero bias, the nominal coverage or the level of the test.
}

\section{Messages and common problems}{

\code{a scenario must not set 'seed'}: remove it. \code{target "cif" needs the truth of the scenario}: give \code{times}.
\code{method "km" has no covariates}: give a truth of one row (\code{truth_at}). \code{'file' holds the results of another
study}: the scenarios, methods, targets, seed or generator changed.
\code{method "cifreg_binom" is a model of the time ... only}: give the \code{time} of the method and \code{times} of the study a time in common.
}

\section{Works with}{

The data frames of \code{sim_surv()} and the models named under \code{methods}. Intervals of curves are those of \code{km} and
\code{aj}, the limits that parametric \code{csc} returns and the Wald intervals of the standard errors of \code{directcif}; for \code{cox},
\code{parsurv}, \code{cure}, \code{fg} and semiparametric \code{csc} no coverage of curves is reported (a user method can
return \code{lower} and \code{upper}). \code{cifreg_binom} and \code{pseudo_glm} are models of chosen times: \code{"cif"} (for \code{pseudo_glm} the measure of its
\code{type}) is compared with the truth at the times of the fit that are also in \code{times}; \code{cifreg_binom} with \code{exposure} has standard errors and
coverage. A model of one cause is compared with the truth of its own cause. \code{coef()}, \code{predict()} and the evaluators are not defined for the result.
}

\section{Validation}{

The mean estimate, bias, relative bias, empirical and model-based standard error, mean squared error, coverage,
bias-eliminated coverage, rejection rate and their Monte Carlo standard errors agree with those of
\code{rsimsum::simsum()} (version 0.13.1) on the same replicates, with differences below \eqn{10^{-10}}
(\code{validation/oracle_tests}). The run times are not part of that comparison.
}

\examples{
sc <- expand_scenarios(n = c(100, 200), build = function(n) list(n = n,
        covariates = list(x = sim_normal()),
        causes = list(baseline = "weibull", rate = 0.1, shape = 1.2, formula = ~ x, coef = 0.5),
        censoring = cens_exponential(0.05)))
res <- sim_study(sc, list(cox = list(fit = "cox", formula = Event(time, status) ~ x)),
                 nrep = 20, seed = 1)
res                       # bias and coverage of the log hazard ratio
head(as.data.frame(res))  # the replicates
}
\references{
Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. \emph{Statistics in
Medicine} 38:2074-2102.

All references: \code{sx_references("sim_study")}.
}
\seealso{
\code{\link{sim_surv}}, \code{\link{sim_describe}}, \code{\link{expand_scenarios}}
}
