\name{model_guide}
\alias{model_guide}
\title{Guide to the choice of a model for a survival question}
\usage{
model_guide(
  formula,
  data,
  goal = c("effect", "prediction", "extrapolation", "description"),
  estimand = c("rate", "risk", "both"),
  cause = 1L,
  times = NULL,
  horizon = NULL,
  alpha = 0.05,
  compare = FALSE,
  scan = FALSE,
  folds = 5L,
  seed = NULL,
  rng = c("R", "core"),
  depth = c("standard", "quick", "full"),
  families = "auto"
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates} (use \code{~ 1} for no covariates), or \code{Interval(left, right) ~ covariates}
for interval-censored times. With competing events the status is 0 for censored and 1, 2, ... for the causes.}

\item{data}{the data frame.}

\item{goal}{the aim, always given: \code{"effect"} (the effect of a covariate or treatment), \code{"prediction"} (risk of new
subjects), \code{"extrapolation"} (survival beyond the follow-up) or \code{"description"} (curves of the data).}

\item{estimand}{needed with competing events and ignored with one event type: \code{"rate"} (the cause-specific hazard: aetiology),
\code{"risk"} (the cumulative incidence: incidence and prognosis) or \code{"both"}. The data cannot decide it (Austin et al.
2016, Table 3; Andersen et al. 2012).}

\item{cause}{the cause of interest with competing events (default 1).}

\item{times}{the time points (positive, finite) at which the fitted families are compared (default: the quartiles of the event times).}

\item{horizon}{the time to which the model is to be used (default: the 90th percentile of the event times). A horizon beyond
the follow-up is an extrapolation whatever the \code{goal}: the route, the models and the calls are then those of an extrapolation.}

\item{alpha}{the level at which the test of proportional hazards counts as evidence against proportionality (default 0.05).
No source fixes it: it is your choice, and the p-value is always shown.}

\item{compare}{\code{TRUE} also compares, by cross-validation with \code{\link{compare_models}}, the semiparametric model, the best
standard family and the best Royston-Parmar fit (the data decide for prediction inside the follow-up); default \code{FALSE}.}

\item{scan}{\code{TRUE} also runs \code{\link{model_scan}} (cross-validated ranking of many candidate models); default \code{FALSE}.}

\item{folds, seed, rng}{for \code{compare = TRUE} and \code{scan = TRUE}, as in \code{\link{compare_models}} and \code{\link{model_scan}} (\code{folds = 0}:
\code{compare} without cross-validation; the scan needs at least 2).}

\item{depth, families}{for \code{scan = TRUE} only: how many and which models the scan tries, as in \code{\link{model_scan}}
(\code{depth = "full"}: every form of model that can be ranked).}
}
\value{
An object of class \code{SurvXModelGuide}. \code{print} (the answer in short, the kind of model with the evidence, and the models to use with their calls), \code{summary} (every row with
  its reason), \code{plot} and \code{ggplot2::autoplot} (the figures below),
  \code{as.data.frame(x, what = )} with \code{"models"}, \code{"route"}, \code{"profile"}, \code{"families"}, \code{"nested"}, \code{"checks"} or
  \code{"directcif"}, \code{\link{report}(x, file)} (one HTML file with the summary, the figures, the tables, the methods in words, the settings,
  the call and the references). \code{coef}, \code{vcov}, \code{predict} and the like stop with a message.
}
\description{
For a stated question (the aim and, with competing events, the estimand), \code{model_guide()} gives the \emph{route}
(non-parametric, semiparametric, parametric, flexible parametric) with the rule and the evidence, lists every model of the package
as recommended, alternative or not for that question and for the features of the data, each with its reason, its source and the call
to run; for a parametric model it fits the standard and the Royston-Parmar families and compares them; it runs the tests of
proportional hazards of the models that answer the question. It assists and does not decide: the aim and the estimand are asked
and never read from the data, and the result is a table of reasons, not a single best model.

\strong{Use it when} it is not clear which function answers the question, whether the question calls for a semiparametric or a
parametric model, or before a parametric model is chosen for an extrapolation. \strong{Use something else when} candidate models
are to be ranked by prediction (\code{\link{model_scan}}), when given models are to be compared (\code{\link{compare_models}}), or
when one term of a model is to be judged (\code{\link{term_value}}).
}
\details{
\strong{Route.} The rules, each with its source: G1, a horizon beyond the follow-up or smooth absolute curves need a parametric
model (a semiparametric model has no baseline beyond the last event); G2, inside the follow-up with the effect of covariates
the aim and proportional hazards supported, a semiparametric model; G3, proportional hazards not supported (the Holm-adjusted test at level
\code{alpha}): stratify, allow a time-varying effect, or use a measure without proportionality; with competing events, the risk
asked and the effect the aim, \code{\link{cifreg_binom}} then comes before \code{\link{fg}}, with the variable whose effect is not proportional as
its \code{exposure} when it is categorical; G4, a Royston-Parmar fit
clearly better than the Weibull (AIC more than 2 lower) means that a standard family may not describe the observed hazard; G5,
competing events: the estimand decides; G6, interval-censored data and a plateau; G7, prediction inside the follow-up: the
data decide, by cross-validation. See Latimer (2011, sec. 5-6), Rutherford et al. (2020, sec. 7), Austin et al. (2016) and Austin
and Fine (2017).

\strong{Features of the data.} A model that does not accept a feature of the formula (delayed entry, interval censoring,
\code{cluster()}, \code{strata()}, \code{offset()}, \code{frailty()}) is listed as \dQuote{not for this data} with the reason, as are
the regression models when the formula has no covariates. For interval-censored times \code{\link{parsurv}} is the regression model and
\code{\link{turnbull}} gives curves by group. What
each function accepts was found by fitting it with each feature, and the test of the package repeats it.

\strong{Data profile.} Subjects, events of every cause, censoring, number of coefficients, events per coefficient, follow-up,
delayed entry, interval censoring, clusters and ties. No threshold is applied to them: none is given in the sources.

\strong{Family step} (\code{goal = "extrapolation"} or \code{"description"}, or a horizon beyond the follow-up). The exponential,
Weibull, Gompertz, log-normal, log-logistic and generalized gamma families and the Royston-Parmar family with 2, 3 and 4
degrees of freedom are fitted with \code{\link{parsurv}} (Latimer 2011, sec. 5 item 3; with competing events the cause of interest,
the other events being censored, which is the cause-specific hazard). AIC and BIC compare all of them (the BIC uses the number of
events); a difference of AIC of 2 or less means that both models have substantial support (Burnham and Anderson 2004), and the
AIC is a guide, never the only basis for an extrapolation (Rutherford et al. 2020, sec. 3.2.3). The likelihood-ratio test is given
only inside the generalized gamma: Weibull (Q = 1), log-normal (Q = 0, an interior point) and exponential (Q = 1 and scale 1), and
for the exponential in the Weibull (Cox et al. 2007; Latimer 2011, sec. 3.3: it is not a test between different distributions).
The table also gives the survival at the \code{times} of a typical subject, so that the divergence of the extrapolations is seen.
Piecewise models are not fitted automatically: their cut points are arbitrary (Rutherford et al. 2020, sec. 3.5.3).

\strong{directcif step} (competing events, \code{estimand = "risk"} or \code{"both"}, and \code{goal = "extrapolation"} or
\code{"description"} or a horizon beyond the follow-up). \code{\link{directcif}} is fitted with the baselines \code{"gompertz"},
\code{"gompertz3"}, \code{"weibull"}, \code{"mix_weibull"}, \code{"logistic3"} and \code{"spline"} and the links \code{"PH"} and
\code{"PO"}, by the joint likelihood of all causes and by the constrained estimation, which keeps the incidences of all causes
adding up to at most 1 (Jeong and Fine 2006, 2007; Shi, Cheng and Jeong 2013). With the constrained estimation the other causes take a modified logistic
or a Weibull time distribution (the default of \code{directcif}): the logistic cannot follow a timing close to exponential and then does not converge.
The difference of AIC is taken inside each estimation and form. AIC and BIC (the BIC counts the events of all
causes) compare them as for the families, with the same reading of the difference of AIC. The table gives the cumulative incidence
of the cause of interest at the horizon for a typical subject and the sum of the incidences of all causes there: a sum above 1
means that the fit is not a possible distribution at that horizon, and the guide says so. Baselines with a plateau and those
without one agree inside the follow-up and part beyond it: the data cannot choose between them.

\strong{Checks.} The test of proportional hazards of the model that answers the question: \code{\link{cox}} (one event type),
\code{\link{csc}} for the rate, \code{\link{fg}} for the risk, both for \code{"both"} (Latouche et al. 2013). The table has the
p-value of every covariate and the one adjusted by the method of Holm (1979) over all of them; the route uses the smallest
adjusted p-value, so that many covariates do not make the verdict doubtful by chance alone. Where proportionality is not
supported for a covariate, the calls to run take it into account: \code{cox()} with \code{tt(x)} and the logarithm of time for a numeric
covariate (\code{goal = "effect"}), \code{strata()} for a categorical one, and \code{\link{parsurv}} with the covariate in the shape of the
hazard (\code{anc = }; a Royston-Parmar spline unless a family was chosen). With one event type and \code{goal = "prediction"} that spline model is the
recommended one, because a Cox model with \code{tt()} has no \code{predict()}; the Cox model with constant effects becomes an alternative. Interactions and transformed covariates are left as they are, and the text says what can be done.

\strong{What the guide does not do.} The fit to the observed data (internal validity) says nothing about the plausibility of the
extrapolated part; with much censoring that plausibility, judged from external data, expert opinion and background mortality,
matters more than the fit (Latimer 2011, sec. 3.5-3.6). The package has no background mortality and no external data: the result
states them as assumptions to be settled outside, and does not compute them. Choosing a model on the same data makes later
intervals too narrow: inference after selection has none of the guarantees of a model chosen in advance, and correcting it needs
simultaneous inference over the submodels (Berk et al. 2013, for linear regression; not offered here).
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Figures}{

\code{plot(x, what = )} (base graphics) and \code{ggplot2::autoplot(x, what = )} (an ordinary \code{ggplot}) draw the same figure.
One event type: \code{what = "loglog"}, the log of the cumulative hazard against log time of the Kaplan-Meier estimate by group
(\code{\link{km}}), with the Weibull fit as a straight line: straight lines mean a Weibull (slope 1 exponential), parallel lines
proportional hazards, lines that bend that a standard family does not fit (Latimer 2011, sec. 3.2 and 6, step 1); \code{"hazard"},
the kernel-smoothed hazard of all subjects (\code{\link{hazard_np}}) with the fitted hazards of a typical subject; \code{"survival"},
the Kaplan-Meier curve with the fitted survival to the horizon, the end of follow-up marked and the numbers at risk under the curves.
Competing events: \code{"incidence"}, the cumulative incidence of every cause by group (\code{\link{aj}}); \code{"ratios"}, the
cause-specific hazard ratios (\code{\link{csc}}) and the subdistribution hazard ratios (\code{\link{fg}}) of every cause for every term, on a
log axis. \code{what = "auto"} (default) draws \code{"survival"} when the family step was run, \code{"loglog"} otherwise, and \code{"incidence"}
with competing events. A figure of the other kind of question, delayed entry for the Kaplan-Meier figures, interval-censored times and a formula
without covariates for \code{"ratios"} stop with a message.

Arguments of both: \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and \code{caption} (the note under the figure): not given, the
text of the package; a string replaces it; \code{NULL} removes it. \code{band} (confidence bands and intervals), \code{fitted} (the fitted
curves and the Weibull line), \code{followup} (the end of follow-up and the horizon), \code{atrisk} (the numbers at risk) and
\code{reference} (the line at 1) switch a layer off, \code{legend} the legend; \code{families} names the fitted families to draw
(default those within 2 of the smallest AIC, \code{"all"} for all); \code{col}, \code{lty} and \code{lwd} give colours, line types and
the line width. The default palette is colour-blind safe and lines also differ by type. The hazard and survival of the fitted curves are
those of a typical subject (mean of numeric covariates, first level of factors and text, \code{FALSE}); the Kaplan-Meier and observed hazard curves are of all subjects, so the
two agree when the covariates have little effect.
}

\section{Interpreting the result}{

\dQuote{recommended} means that the function answers the question asked, not that it fits best. Read the family table together
with \code{plot(x, what = "hazard")}, which draws them against the observed hazard:
families within 2 of the smallest AIC are not separated by the data and must be separated by what is known outside it. With
competing events and \code{estimand = "both"}, report both sets of results side by side (Latouche et al. 2013).
}

\examples{
set.seed(1)
d <- data.frame(x = rnorm(200), time = rexp(200, 0.2), status = rbinom(200, 1, 0.8))
g <- model_guide(Event(time, status) ~ x, d, goal = "extrapolation", horizon = 15)
g
as.data.frame(g, what = "families")
plot(g, what = "survival")
plot(g, what = "loglog")
}
\references{
All references: \code{sx_references("model_guide")}.
}
\seealso{
\code{\link{model_scan}}, \code{\link{report}}, \code{\link{compare_models}}, \code{\link{term_value}}, \code{\link{parsurv}}, \code{\link{ph_test}}
}
