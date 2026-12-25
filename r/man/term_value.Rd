\name{term_value}
\alias{term_value}
\title{Value of the terms of a model}
\usage{
term_value(
  fit,
  drop = NULL,
  add = NULL,
  measures = "auto",
  times = NULL,
  folds = 5L,
  B = 0L,
  by = NULL,
  seed = NULL,
  rng = c("R", "core"),
  level = 0.95,
  prediction = TRUE
)
}
\arguments{
\item{fit}{a model fitted by \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{parsurv}},
\code{\link{directcif}} or with \code{frailty()}; or a named list of such models, which gives one block of rows for each. The model
must have been fitted with \code{data = }, and the data must still exist where \code{term_value()} is called: the formula is
changed through the call of the model. They are looked for there and then where the formula of the model was written; data that
were changed after the fit are refused.
Models that are refused, each with a message naming the class and what to use instead: penalised models
(\code{\link{fg_path}}: the penalty chooses the terms), cure models (two formulas; refit with the terms changed and compare with
\code{\link{compare_models}}), landmark models (\code{landmark()} and its super models: fitted to stacked data of several landmark
times), binomial regression (\code{binreg()}), interval-censored \code{turnbull()}, and the nonparametric Kaplan-Meier and
Aalen-Johansen results, which have no terms. See the section \emph{Models accepted}.}

\item{drop}{\code{NULL} (default) removes every removable term in turn. Otherwise the terms to remove, as written in the formula:
\code{"x"}, \code{"strata(g)"}, \code{"frailty(g)"}, \code{"offset(x)"}, \code{"cluster(g)"}, and for the data design
\code{"weights"} and \code{"entry"} (delayed entry). A term that is part of an interaction cannot be removed alone (a model with
\code{x:z} keeps \code{x} and \code{z}); \code{"x*"} removes \code{x} together with every term that contains it, which tests that
\code{x} has no effect at all (the degrees of freedom of the test are those of all the terms removed). By default such a term
appears only in this form.}

\item{add}{\code{NULL} (default) adds nothing. Otherwise the terms to try, as text: \code{"z"}, \code{"x:z"}, \code{"strata(g)"},
\code{"frailty(g)"}, \code{"cluster(g)"}, \code{"ns(x, 3)"}. Delayed entry and case weights are given by the name of a column of the
data: \code{add = list("z", entry = "t0", weights = "w")}. With \code{drop = NULL} and \code{add} given, only the additions
are tried; with both given, each drop and each addition is its own row. An element adds terms only; several terms in one
element (\code{"z + x:z"}) are tried together.}

\item{measures}{\code{"auto"} (Brier score, integrated Brier score when there are two or more times, AUC and calibration) or
any of \code{"brier"}, \code{"ibs"}, \code{"auc"}, \code{"calibration"}, \code{"d"}, as in \code{\link{compare_models}}.
Only the Brier score, the integrated Brier score and the AUC have a paired difference.}

\item{times}{the time horizons, in the time unit of the data, at which the prediction block is computed (positive numbers).
\code{NULL} (default): the quartiles of the event times of the model (of the first one of a list, for all).}

\item{folds}{number of folds of the cross-validation of the prediction block (default 5; whole clusters are kept together for
clustered and frailty data). \code{0} gives the apparent values only: the model is judged on the data it was fitted to, which
always favours the larger model. One fold is refused.}

\item{B}{number of bootstrap samples (subjects, or whole clusters) for an interval of the difference of the AIC of the model terms and for
the interval and p-value of the difference of every coefficient (default 0: none; it is the only inference offered for the
difference of a coefficient), otherwise at least 20. Every sample refits the model and every change; a cluster drawn twice
is two clusters.}

\item{by}{the measure that names the reference of the paired differences, as in \code{\link{compare_models}} (\code{"brier"},
\code{"auc"} or \code{"ibs"}); by default the first of them that is computed.}

\item{seed, rng}{random numbers of the folds and of the bootstrap, as in the other functions: \code{rng = "R"} (default) uses R's
generator after \code{set.seed(seed)}, \code{"core"} the generator of the core (needs a whole-number seed). \code{seed = NULL}
draws one.}

\item{level}{level of the bootstrap interval and of the intervals of the figure (default 0.95).}

\item{prediction}{\code{TRUE} (default) computes the prediction block; \code{FALSE} leaves it out, so that only the refits, the
likelihood-ratio tests, the AIC and BIC and the changes of the estimates are computed (much faster for a large data set).}
}
\value{
An S7 object of class \code{SurvXTermValue}. \code{print(x)} gives one summary table when there are several changes and the three tables
  when there is one; \code{print(x, change = "drop x")} (a name or a number) gives the three tables of that change. \code{summary(x)} gives one table (one row per change: group, parameters, change
  of AIC and BIC, likelihood-ratio statistic, degrees of freedom and p-value, the largest change of an estimate and of a standard error,
  and the paired difference of the first measure with its Holm p-value). \code{as.data.frame(x, what = )} gives
  \code{"fit"} (log-likelihoods, parameters, AIC and BIC of both models and their differences base - new, test and its reason, convergence), \code{"prediction"} (base, change, data
  \code{"cv"} or \code{"apparent"}, measure, time, difference, standard error, p, Holm p), \code{"inference"} (per coefficient: estimate, standard
  error and Wald p of both models, \code{estimate_diff}, \code{diff_over_se}, \code{se_ratio}, and with \code{B > 0} \code{boot_lower}, \code{boot_upper},
  \code{boot_p}), \code{"complexity"},
  \code{"bootstrap"} (lower and upper limit of the difference of the AIC, base - new, and the share of samples in which the model with the change had the lower AIC), or
  \code{"changes"}. Slots: \code{comparison} (the \code{ModelComparison} of each base), \code{notes}, \code{times}, \code{folds}, \code{B},
  \code{level}, \code{n}. \code{plot(x, measure = )} and \code{autoplot(x, measure = )} draw the difference (base - new) of \code{"brier"},
  \code{"auc"}, \code{"ibs"}, \code{"aic"} or \code{"bic"} for every model term, with the arguments \code{interval}, \code{reference},
  \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} (default text, a string, or \code{NULL} to remove), \code{col}
  and \code{lwd}; with several models the name of the model stands before each change.
}
\description{
For each term of a fitted model, \code{term_value()} refits the model with the term removed (or with a term added) and reports four
things: what the change does to the likelihood (likelihood-ratio test, AIC, BIC), to the prediction of new subjects
(cross-validated, paired differences of the measures of \code{\link{compare_models}}), to the other coefficients and their
standard errors, and to the number of parameters. Each row compares one change with the model as fitted, never a cumulative path.
No published source defines the value of a term as one quantity; each ingredient has its source (Wilks 1938; Self and Liang 1987;
Akaike 1974; Schwarz 1978; Volinsky and Raftery 2000; Holm 1979; Hastie et al. 2009), and putting them side by side is an
extension of this package (project rule 10(c)), checked by the simulation of the Validation section.

\strong{Use it when} the question is whether a term of a model earns its place: a covariate, an interaction, a non-linear form
such as \code{ns(x, 3)}, \code{strata(g)}, a time-dependent effect \code{tt(x)}, an \code{offset()} or a \code{frailty()} term, for
one event type (\code{\link{cox}}, \code{\link{parsurv}}, frailty models) or competing risks (\code{\link{csc}},
\code{\link{fg}}, \code{\link{directcif}}), with or without delayed entry, clusters and weights. It also shows how the estimates
move when a feature of the data design (delayed entry, \code{cluster()}, case weights) is dropped or added.

\strong{Use something else when} many candidate models are to be searched (\code{\link{model_scan}}), when models that are not
variants of one formula are to be compared (\code{\link{compare_models}}, \code{\link{anova}} for nested fits), when one model is
to be validated (\code{\link{assess}}), or when the covariates are penalised (\code{\link{fg_path}}: the penalty chooses the terms).
}
\details{
\strong{What is computed.} Every change gives one refit with the same call as the model, the formula changed, and the complete cases
of every variable used by any change, so that all models have the same subjects. Four blocks of results are kept
(\code{as.data.frame(x, what = )}); \code{print(x, change = )} shows them for one change as three tables, in which the left value
is always the \emph{model as fitted} (\code{base}) and the right value the \emph{model with the change} (\code{new}), and every
difference is \emph{base - new}.

\strong{Table 1, general measures (block \code{"fit"} and \code{"complexity"}).} Events, parameters (a frailty model counts its variance
\eqn{\theta}{theta}), coefficients, log-likelihood, AIC, BIC and convergence of both models, the difference and, on the log-likelihood row,
the p-value of the likelihood-ratio test where the two models are nested and their likelihoods comparable (Wilks 1938). The BIC uses the
number of events as the sample size (Volinsky and Raftery 2000). No p-value exists for a difference of AIC or BIC (Burnham and Anderson 2002
give a rule of thumb, not a test); with \code{B > 0} the block \code{"bootstrap"} gives an interval of the difference of the AIC. The
likelihood-ratio test and the differences of the likelihoods are left empty, with the reason printed under the table, for
\code{strata()} (the partial likelihoods of a stratified and an unstratified model differ), the Fine-Gray model (a pseudo-likelihood; the AIC
and BIC are still shown), a robust variance, and the features of the data design (delayed entry changes the risk sets, so the two
likelihoods are different functions: their values are shown, without a difference). For \code{offset()} the AIC and BIC are compared but
there is no test (a coefficient fixed at 1, so the models are not nested); \code{offset()} has no coefficient and so no row in Table 3.
For \code{frailty()} the model without the frailty is the fit at \eqn{\theta = 0}{theta = 0}, and the test uses the half chi-square
distribution, because the variance is on the boundary of its space (Self and Liang 1987; the same code as \code{\link{cox}} with
\code{frailty()}).

\strong{Table 2, measures of prediction (block \code{"prediction"}).} For the model as fitted and the model with the change: the Brier score
and the AUC at each time, the integrated Brier score, calibration error, ICI and observed/expected, and, if requested, D and R2_D, in
cross-validation with the same folds for both (for \code{folds = 0}, on the data used for fitting), from \code{\link{compare_models}}. The difference
is base - new; the p-value is that of the paired difference from the influence functions of that function, adjusted by Holm (1979) over
the changes of the same measure and time. It exists for the Brier score, the AUC and the integrated Brier score; no test of a difference of
calibration, D or R2_D is published, so that column is empty. A feature of the data design is not judged by prediction (the table says so),
and a model that cannot be scored (delayed entry, for example) leaves the table empty with a note. A frailty model is scored for a new cluster
(the marginal prediction), with folds of whole clusters. A Cox, cause-specific Cox or Fine-Gray model without its last covariate has
the likelihood of that model at \eqn{\beta = 0}{beta = 0} and is scored as the Kaplan-Meier or Aalen-Johansen estimate, the same risk for
every subject.

\strong{Table 3, coefficients (block \code{"inference"}).} Every coefficient of either model: estimate, standard error and Wald p-value of
the model as fitted and of the model with the change, the difference of the estimates (base - new), and the difference divided by the
standard error of the model as fitted (a descriptive size, not a test). A coefficient that belongs to the term removed or added is listed
with the other side empty. For \code{frailty()} a further row gives \eqn{\theta}{theta} and its standard error (no Wald p-value). With
\code{B > 0} the table adds the percentile bootstrap interval of the difference and its two-sided p-value, \eqn{\min\{1,
2(k + 1)/(B' + 1)\}}{min(1, 2 (k + 1) / (B' + 1))}, with \eqn{k}{k} the smaller number of the \eqn{B'}{B'} successful samples on one side of 0
(Davison and Hinkley 1997, ch. 4). \strong{There is no analytic test of the difference of a coefficient between two models fitted to the same
data for these models in the literature used here} (the Hausman and Clogg tests are for other models); the bootstrap is the only inference
offered.

\strong{Two groups of changes.} \emph{Model terms} (covariates, interactions, non-linear forms, \code{strata()}, \code{tt()},
\code{offset()}, \code{frailty()}) are judged by the tables. \emph{Design features} (delayed entry, \code{cluster()}, case
weights; group \code{"design"}) are never ranked better or worse: only the change of the estimates and standard errors is shown, with
the statement that it is not a criterion, because a gain or loss of prediction is no reason to drop delayed entry or to ignore
clusters. Dropping \code{cluster()} leaves the estimates unchanged and changes only the (robust) standard errors and p-values. The
prediction measures are computed without the case weights.

\strong{Coefficients of different meaning.} The coefficients of a Cox model change when a covariate is added or removed even if it is
uncorrelated with the others (non-collapsibility of the hazard ratio), so a difference is not always a bias from an omitted variable. The
coefficients of a frailty model are conditional on the cluster, those of the same model without the frailty are population averages:
they differ by construction.
}
\section{Models accepted}{

Accepted: \code{\link{cox}} (also with \code{frailty()}, \code{strata()}, \code{offset()}, \code{cluster()}, \code{tt =}, delayed entry
and weights), \code{\link{fg}}, \code{\link{csc}} (semiparametric and with a parametric \code{baseline =}), \code{\link{parsurv}} and
\code{\link{directcif}}; and a named list of such fits. Conditions: the fit was made with \code{data = } and the data still exist; case
weights can be added only to \code{cox}, \code{fg} and \code{parsurv}; \code{tt()} can be added only to a \code{cox} fit made with
\code{tt = }.
Refused with a message that names the class: \code{\link{fg_path}} (the penalty chooses the terms), \code{cure()} (two formulas),
the landmark models of \code{\link{landmark}} (stacked landmark data), binomial regression and pseudo-observation models, interval-censored
\code{turnbull()}, the Kaplan-Meier and Aalen-Johansen results (no terms), and any other object. For a refused model, refit it with the
terms changed and compare the fits with \code{\link{compare_models}}.
}

\section{Interpreting the result}{

Read a row as "what happens if this one change is made to the model as fitted". Every difference is \emph{base - new}, the model as
fitted minus the model with the change, so the sign tells which model has the larger value. For the AIC, BIC and the Brier scores a
smaller value is better: a positive difference means that the model with the change is better, a negative one that it is worse. For the
AUC a larger value is better, so the reading is the opposite. For a removed term, a positive \code{dAIC} therefore means that the model
is better without the term; for an added term, that it is better with it. The sign is only the direction: whether it is more than
chance is judged by the p-values (the likelihood-ratio test for the fit, the Holm-adjusted p for the prediction), and differences of the
AIC below about 2 are usually not worth a decision. A small likelihood-ratio p says that the term improves the description of this sample;
the cross-validated difference of the Brier score says whether it improves the prediction of new subjects. For example, removing a
covariate with \code{dAIC = -11.5}, a small test p and a Brier difference of \eqn{-0.006}{-0.006} (Holm p = 0.007) means that the model
without it fits and predicts worse: the term helps. \code{dAIC = +1.7} with a Brier difference near 0 and a large p means that the
model is no worse without the term, which can go. When the test and the cross-validation disagree, the term fits this sample and does not
predict. The apparent values (\code{folds = 0}) always favour the larger model and are not a basis for removing a term. A large
\code{max_se_ratio} of a design row says that the standard errors depend on that feature; a large \code{max_coef_change} says that
the estimates do. Neither says that the feature should be dropped. \code{print(x, change = "drop x")} shows the three tables of one change, with the values of both models of which the differences are made. In the figure, each point is one change; the dotted line at 0 means no
difference; the direction is written in the subtitle.
}

\section{Assumptions and how to check them}{

The assumptions are those of the model that is refitted (\code{\link{ph_test}}, \code{\link{link_test}}, \code{\link{cum_resid_test}})
and, for the likelihood-ratio test, that the larger model is correctly specified. The cross-validated measures need the censoring
to be independent of the event given the covariates, as in \code{\link{compare_models}}. The p-values are not adjusted for the
fact that the terms were chosen by looking at the data: a term kept because it scored well is not tested fairly by the same data.
}

\section{Messages and common problems}{

\describe{
  \item{"drop: 'x' cannot be removed alone, because 'x:z' contains it"}{a main effect inside an interaction; remove the interaction
    (\code{drop = "x:z"}) or test the term with everything that contains it (\code{drop = "x*"}).}
  \item{"the data of the model ... is not found"}{the data frame named in the call of the model no longer exists where
    \code{term_value()} is called; fit the model with \code{data = } a data frame that exists.}
  \item{"No test for ...: ..."}{printed after the table for each change without a likelihood-ratio test, with the reason.}
  \item{"prediction block not computed: ..."}{the models could not be scored by \code{compare_models()} (the reason follows); the
    other three blocks are still given. \code{prediction = FALSE} leaves the block out on purpose.}
  \item{"the weights of the model have n values for m rows of data"}{the weights do not match the data frame (rows with missing
    values were dropped in the fit): refit with complete data.}
  \item{"add: tt() needs the function tt = of cox()"}{a time-dependent term can be added only to a model fitted with \code{tt =}.}
  \item{"the call of the model gives another model now ..."}{the data frame was changed after the fit, so that the first model of
    every comparison would not be \code{fit}: fit the model again.}
  \item{"add: '...' removes ...", "... is part of the outcome", "... is not a column of the data"}{an element of \code{add} is a term, or
    several joined by \code{+}, made of columns of the data other than the outcome.}
  \item{"prediction: ..."}{a warning of \code{compare_models()}, for example times after the last observed time.}
  \item{"change: one of ..."}{\code{print(x, change = )} was given a name that is not one of the changes.}
  \item{"... cannot be used: ..."}{the object is not a regression model with a formula (a penalised model, a forest, a cure model).}
}
}

\section{Works with}{

\code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}} (also with a parametric baseline), \code{\link{parsurv}}, \code{\link{directcif}}
and the models with \code{frailty()}. Refused with a reason: \code{\link{fg_path}}, \code{\link{rforest}}, \code{\link{cure}} and every
object that is not a model. The result answers \code{print}, \code{summary}, \code{as.data.frame(x, what = )}, \code{plot},
\code{autoplot}, \code{nobs} and \code{\link{sx_references}}; \code{coef}, \code{vcov}, \code{confint}, \code{logLik},
\code{residuals}, \code{update}, \code{formula}, \code{model.matrix}, \code{AIC} and \code{BIC} stop with a message that says
where the number is, and the evaluators (\code{\link{assess}}, \code{\link{adjusted_risk}}, \code{\link{time_effects}},
\code{\link{compare_models}}) do not take it: give them a model.
}

\section{Validation}{

The likelihood-ratio tests, the changes of the AIC and the refitted coefficients equal those of \code{survival::coxph()} with
\code{anova()} (Efron ties; five covariates, n = 300 to 30000): largest absolute difference \eqn{4 \times 10^{-9}}{4e-9} in the
chi-square statistic and \eqn{7 \times 10^{-9}}{7e-9} in the p-value. The half chi-square test equals that of the frailty fit.
No package gives the combination, so the check is a simulation with a known truth (100 replications, \code{validation/term_value/}):
the hazard depends on a term \code{x} (log hazard ratio 0, 0.3, 0.6), on \code{z}, and not on a null covariate \code{u}. The
likelihood-ratio test of the null terms was below 0.05 in 1 to 5 per cent of the replications (n = 150 and 400); its power for
\code{x} was 0.85 (n = 150, 0.3), 1.00 otherwise. The cross-validated Brier score was worse without \code{x} in 100 per cent
of the replications at 0.6, and better without \code{u} in 68 to 83 per cent (a noise term costs prediction). The Holm-adjusted
paired test of the Brier difference is conservative: it detected \code{x} (0.6) in 35 per cent of the replications at n = 150 and
94 per cent at n = 400, and a null term in 4 to 12 per cent. Speed against \code{coxph()} with \code{anova()} for the same task
(\code{prediction = FALSE}): 0.6 times at n = 300 (a fixed cost of about 10 ms), 1.35 at 3000 and 2.35 at 30000.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(1)
d <- data.frame(x = rnorm(200), z = rnorm(200), u = rnorm(200))
d$time <- rexp(200, 0.3 * exp(0.6 * d$x + 0.3 * d$z)); cens <- rexp(200, 0.1)
d$status <- as.integer(d$time <= cens); d$time <- pmin(d$time, cens)
fit <- cox(Event(time, status) ~ x + z + u, data = d)
## every term removed in turn: look at dAIC (base - new: negative when a removed term helps), the
## test, and the cross-validated Brier difference
tv <- term_value(fit, folds = 3, seed = 1)
tv
## the values of the two models, one block at a time, and a term to try
print(tv, change = "drop u")
as.data.frame(tv, what = "inference")
term_value(fit, drop = "u", add = "x:z", folds = 0)
## without the prediction block (fast for large data)
term_value(fit, prediction = FALSE)
plot(tv)
}
\references{
Wilks SS (1938). The large-sample distribution of the likelihood ratio for testing composite hypotheses. Annals of Mathematical
  Statistics 9:60-62.

Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard
  conditions. Journal of the American Statistical Association 82:605-610.

Volinsky CT, Raftery AE (2000). Bayesian information criterion for censored survival models. Biometrics 56:256-262.

Holm S (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics 6:65-70.

Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed. Springer, New York, Section 7.10.

All references: \code{sx_references("term_value")}.
}
\seealso{
\code{\link{compare_models}}, \code{\link{model_scan}}, \code{\link{anova}}, \code{\link{assess}}, \code{\link{cox}},
  \code{\link{fg}}, \code{\link{csc}}
}
