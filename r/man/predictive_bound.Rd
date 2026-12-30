\name{predictive_bound}
\alias{predictive_bound}
\title{Lower predictive bound for the time to an event}
\usage{
predictive_bound(
  fit,
  data,
  time = NULL,
  status = NULL,
  cause = NULL,
  alpha = 0.1,
  horizon,
  method = c("aipcw", "ipcw", "cor"),
  survival = NULL,
  censoring = "km",
  beta = seq(0, 1, length.out = 201L),
  split = NULL,
  model = c("csc", "fg"),
  seed = NULL,
  rng = c("R", "core"),
  incidence = NULL
)
}
\arguments{
\item{fit}{either a formula \code{Event(time, status) ~ covariates}, with \code{split =} (the function splits \code{data} and fits the
model), or a model of the cumulative incidence of the cause of interest, fitted to the training data:
\code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}}, \code{\link{rforest}} (competing risks) or \code{\link{fg_path}}.}

\item{data}{with a fitted model: calibration data, subjects that were not used to fit \code{fit}, with its covariates and the outcome; with a
formula: all the data, to be split.}

\item{time, status}{the outcome in \code{data} (names of columns or vectors; \code{0} censored, \code{1, 2, ...} causes). Default: the
response of the formula of \code{fit}.}

\item{cause}{one cause of interest, a whole number (default: the cause of an \code{fg} fit, else 1).}

\item{alpha}{miscoverage; the bound holds with probability at least \code{1 - alpha}.}

\item{horizon}{the horizon \eqn{\tau}{tau}: bounds are searched in \eqn{[0, \tau]}{[0, tau]}; a bound equal to \code{horizon} means
that the model gives no earlier bound with that level. It has no default: it is a choice of the question.}

\item{method}{\code{"aipcw"} (default; augmented inverse probability of censoring weights), \code{"ipcw"} or \code{"cor"}
(calibrated outcome regression).}

\item{survival}{all-cause survival model (\code{\link{cox}} of the time to any event) when \code{fit} (or \code{incidence}, if given) holds only the cause of
interest and the data have other causes; not needed for \code{csc}, \code{directcif} and competing-risks forests.}

\item{censoring}{\code{"km"} (default; Kaplan-Meier of the censoring times of the training data of \code{fit}, or of \code{incidence} if given) or a
\code{\link{cox}} model of the censoring time (status 0 as the event) fitted to the training data.}

\item{beta}{increasing levels in \eqn{[0, 1]}{[0, 1]} searched, starting at 0.}

\item{split}{with a formula as \code{fit}: the share of \code{data} used for the calibration, a number between 0 and 1. The data are
cut into folds balanced by status: a share \eqn{1/K} (0.5, 0.25, 0.2) takes one of \eqn{K} folds, any other share the nearest whole
number of 20 folds, so that it is met to the nearest 5\% (0.7 takes 14 of 20). The function then fits the model to the rest and everything it needs (all-cause survival, censoring). Not used with a fitted model.}

\item{model}{with a formula: \code{"csc"} (default; all causes, so no other model is needed) or \code{"fg"} (cause \code{cause}, with a
\code{\link{cox}} model of the time to any event for the survival function). Refused when a fitted model is given instead of a formula.}

\item{seed, rng}{seed of the split and generator, as in the other functions with random numbers: \code{rng = "R"} (default) uses
R's generator after \code{set.seed(seed)}, \code{"core"} the generator of the core (needs a whole-number seed).}

\item{incidence}{\code{NULL} (default: \code{fit}) or a second model of the cumulative incidence, of the classes allowed for \code{fit}, fitted to other subjects of
the population of the calibration data. It is needed when \code{fit} was developed in another population: \code{fit} then only defines the
bounds, and \code{incidence} is the outcome model of \code{"aipcw"} and \code{"cor"}; without it a warning says what the level rests on.
\code{incidence = fit} states that \code{fit} belongs to the population of the calibration data: the result is that of \code{NULL}, without the warning. Not used by \code{"ipcw"}; refused with a formula.}
}
\value{
an object of class \code{SurvXPredictiveBound}: \code{predict(object, newdata)} gives the bounds, \code{summary()} the
  calibrated levels, \code{plot()} the estimating functions. Slots: \code{beta_hat} (calibrated level), \code{beta_all} (levels of the
  three methods), \code{beta}, \code{mean_ipcw}, \code{mean_aipcw}, \code{coverage_cor} (the calibration curves), \code{bound} (the bound of
  each calibration subject), \code{horizon}, \code{alpha}, \code{n}.
}
\description{
For each subject, a time below which the event does not happen with probability at least \eqn{1-\alpha}{1 - alpha},
calibrated on a separate sample so that the guarantee holds in finite samples whatever the working model (Farina et al.
2026). The bound is built from the predicted cumulative incidence \eqn{F_1(t \mid x)}{F1(t | x)} of any model, and the
level of that curve is calibrated on calibration data that were not used to fit the model, with censoring (and competing
causes) taken into account.

\strong{Use it when} a statement about one subject is needed ("at least 1 year with probability 90\%"), rather than a
population average.
\strong{Use something else when} an interval for the risk itself is needed: \code{predict()} of \code{\link{fg}}, \code{\link{cif_coherent}}.
}
\details{
Bounds are nested, \eqn{L_\beta(x) = \inf\{t \le \tau : F_1(t \mid x) \ge \beta\}}{L_beta(x) = inf{t <= tau : F1(t | x) >= beta}}
(\eqn{\tau}{tau} if the set is empty). The level is the largest \eqn{\beta}{beta} for which the mean of the estimating function over
the calibration data is not negative, the function being the inverse-probability-of-censoring weighted indicator minus
\eqn{1-\alpha}{1 - alpha} (IPCW), its augmented version (AIPCW; Ezzatabadipour and Delino, submitted) or the mean predicted
coverage (COR). A mean within 1e-12 of 0 counts as 0, so that rounding does not decide between two levels. The censoring survival function enters through its product-integral hazard. The guarantee is
training-conditional and needs independent subjects, censoring independent of the event given the covariates, and calibration data
independent of the training data; models with delayed entry, weights, strata or clusters are refused. A model with
\code{offset()} is accepted (its variables must be in \code{data}); with a formula and \code{split} no offset is available, because the models of
the all-cause survival and of the censoring are fitted with the same right-hand side.
The competing-risks form is cited as submitted. The model that supplies the cumulative incidence must not have seen the
calibration data; the function warns when both have the same times and event types, and cannot check more.

The all-cause survival function \eqn{S} is needed for the augmentation: it is one minus the sum of the incidences when the
model holds all causes, one minus the incidence when the data have one event type, and otherwise \code{survival}.
Incidences that add up to more than 1 by at most 0.001 are tolerated; more is refused.

\strong{A model from another population.} The curve that defines the bounds may be wrong; the calibration does not rely on it. The augmented method
is valid when either the censoring model or the outcome model is correct for the calibration data (double robustness). Without \code{incidence} the
model \code{fit} is also the outcome model, so that for a model from another population only the censoring model protects the level. Give a model fitted to a
training part of the new population as \code{incidence} (a \code{\link{csc}} fit holds all causes, so no \code{survival} is needed) and a censoring model of the same part.
The calibration corrects the level, not the order of the subjects: when \code{fit} does not separate the subjects of the new population
(\code{\link{assess}}: AUC or C-index near 0.5), the bounds are not longer than one bound common to all subjects.
}
\section{Assumptions and how to check them}{

Subjects are independent and followed from time 0; censoring is independent of the event time given the covariates (check
the Cox model of the censoring time given in \code{censoring} with \code{\link{ph_test}}, and compare it with the default
Kaplan-Meier); the calibration data are a random sample from the population the bounds will be used for and were not used to
fit the model. The guarantee is for a new subject drawn from that population, averaged over it: it is not a statement
about every covariate value, and a subject unlike the calibration data has no guarantee. With coarse times (many equal values, such as whole years)
the bounds are conservative, those of \code{"cor"} most: its coverage was 1.00 for 80\% bounds in a simulation with times rounded up to 1/4 of the horizon. Use \code{\link{assess}} to see whether
the model itself is calibrated; a poor model still gives valid but uninformative (early) bounds.
}

\section{Interpreting the result}{

\code{predict(object, newdata)} gives, for each subject, a time \eqn{L}: the event of interest does not occur before
\eqn{L} with probability at least \eqn{1-\alpha}{1 - alpha} (with competing risks the target is the
improper subdistribution time, which is infinite when another cause occurs first, so that such a subject never violates the bound). A bound of 0 says that
no later time is supported at that level; a bound equal to \code{horizon} says that the event is not expected before the horizon.
In the plot, each curve is the mean of an estimating function over the levels \eqn{\beta}{beta}; the calibrated level is
the last one at which the curve is still not below 0 (dashed vertical line). Curves that agree show that the choice of method
does not matter; curves that disagree show that the censoring or survival model matters.
}

\section{Messages and common problems}{

\describe{
  \item{"give the horizon"}{the horizon is a choice of the question and has no default.}
  \item{"... give the all-cause survival function as survival ="}{a model of one cause (\code{fg}) and data with other causes.}
  \item{"... add up to more than 1"}{the model gives impossible incidences for some subjects; give \code{survival =}.}
  \item{"data holds the subjects that the model was fitted to"}{a warning: the bounds have no guarantee; calibrate on other subjects.}
  \item{"the model given as fit is also the outcome model ..."}{a warning of \code{"aipcw"} and \code{"cor"} without \code{incidence}. The function cannot
    see where \code{fit} was developed. In another population: give a local model as \code{incidence}; in the same population: \code{incidence = fit}.}
  \item{"the model has delayed entry, case weights, ..."}{the theory is for independent subjects followed from time 0.}
  \item{"the model given as incidence ..."}{the second model does not hold the cause of interest, gives missing predictions for \code{data}, or (a warning) was fitted to the
    calibration data.}
  \item{"the censoring survival function reaches 0 before the horizon"}{no subject is followed to the horizon; lower it.}
}
}

\section{Works with}{

\code{\link{csc}}, \code{\link{fg}} (with \code{survival =} when other causes occur), \code{\link{fg_path}}, \code{\link{directcif}} (all causes),
competing-risks \code{\link{rforest}}; \code{censoring} takes \code{\link{cox}}. The result answers \code{print}, \code{summary},
\code{as.data.frame}, \code{predict}, \code{plot}, \code{autoplot}, \code{nobs}, \code{formula} and \code{\link{sx_references}}; \code{coef},
\code{vcov}, \code{confint}, \code{logLik}, \code{residuals}, \code{update} and \code{model.matrix} stop with a message, and the
evaluators (\code{\link{assess}}, \code{\link{compare_models}}) do not take it: give them the model.
}

\section{Validation}{

No published code is available as an oracle; the check is a simulation with a known truth (constant cause-specific hazards,
the true improper time of 20000 new subjects generated). Small study, 10 replications of each setting (1000 training
subjects, 300 or 1000 calibration subjects, a correct and a misspecified \code{csc} model, the three methods): mean coverage of
the 90\% bounds 0.898 to 0.907 (lowest single replication 0.876), of the 80\% bounds 0.792 to 0.810 (lowest 0.767). The
guarantee is conditional on the training data and holds up to the sampling error of the calibration set, so single
replications can fall a little below the level. A longer study is left to the final validation.

A model from another population with a censoring model that ignores a covariate (12 replications, 1200 training and 1200 calibration subjects, 80\% bounds): mean
coverage 0.81 with a local outcome model as \code{incidence}, 0.68 without it, 0.73 for \code{"ipcw"}.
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
gen <- function(n) {
  x <- rnorm(n); h1 <- 0.4 * exp(0.5 * x)
  t <- rexp(n, h1 + 0.3); cause <- ifelse(runif(n) < h1 / (h1 + 0.3), 1L, 2L); cens <- rexp(n, 0.15)
  data.frame(x = x, time = pmin(t, cens), status = ifelse(t <= cens, cause, 0L))
}
train <- gen(800); calib <- gen(800)
fit <- csc(Event(time, status) ~ x, data = train)
# incidence = fit: the model is from the population of calib
pb <- predictive_bound(fit, calib, alpha = 0.1, horizon = 6, incidence = fit)
pb
## the same from one data set: the function splits it
predictive_bound(Event(time, status) ~ x, rbind(train, calib), split = 0.5, seed = 1, horizon = 6)
predict(pb, data.frame(x = c(-1, 0, 1)))
## a model from another population: local models of the outcome and of the censoring
other <- gen(800); other$time <- 2 * other$time
old <- csc(Event(time, status) ~ x, data = other)
cens <- cox(Event(time, status == 0) ~ x, data = train)
predictive_bound(old, calib, alpha = 0.1, horizon = 6, incidence = fit, censoring = cens)
plot(pb)
}
\references{
Farina R, Tchetgen Tchetgen E, Kuchibhotla AK (2026). Doubly robust and efficient calibration of prediction sets for
  right-censored time-to-event outcomes. Biometrika 113(3):asag036.

Ezzatabadipour H, Delino R (submitted). Doubly robust calibration of lower predictive bounds for a cause-specific event time
  under competing risks. Submitted to Biometrics.

All references: \code{sx_references("predictive_bound")}.
}
\seealso{
\code{\link{csc}}, \code{\link{fg}}, \code{\link{cif_coherent}}, \code{\link{assess}}
}
