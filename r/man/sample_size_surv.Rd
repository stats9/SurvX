\name{sample_size_surv}
\alias{sample_size_surv}
\alias{power_surv}
\title{Sample size and power of a comparison of survival or of a competing risk}
\usage{
sample_size_surv(
  power = 0.8,
  hr,
  type = c("logrank", "cox", "cause_specific", "subdistribution", "rmst"),
  method = c("schoenfeld", "freedman", "lakatos", "simulation", "royston_parmar"),
  alpha = 0.05,
  sides = 2L,
  ratio = 1,
  accrual = 0,
  followup = NULL,
  survival = NULL,
  competing = NULL,
  prob_event = NULL,
  loss = 0,
  noncompliance = 0,
  dropin = 0,
  hr_times = NULL,
  strata = NULL,
  rho = 0,
  sd_x = NULL,
  r2 = 0,
  integration = c("exact", "simpson"),
  intervals = 100L,
  test = NULL,
  nsim = 1000L,
  seed = NULL,
  rng = c("R", "core"),
  tau = NULL,
  rmst_estimator = c("rp", "km"),
  phi_size = 10000L,
  phi_reps = 50L,
  design = NULL
)

power_surv(n = NULL, events = NULL, hr, ...)
}
\arguments{
\item{power}{Power of the test; one value or several.}

\item{hr}{Hazard ratio of the experimental group to the control group (the subdistribution hazard ratio for
\code{type = "subdistribution"}, the cause-specific hazard ratio of the compared cause for \code{"cause_specific"}). With
\code{method = "lakatos"} or \code{"simulation"}, and with \code{type = "rmst"}, it may change with time: several values
with their start times in \code{hr_times}. With \code{type = "rmst"} it defines the survival of the experimental group,
\eqn{S_1(t) = \exp\{-\int_0^t \Delta(u) h_0(u) du\}}. With
\code{sd_x}: the hazard ratio for a one-unit change of the covariate.}

\item{type}{What is compared: \code{"logrank"}, \code{"cox"}, \code{"cause_specific"}, \code{"subdistribution"} or
\code{"rmst"} (restricted mean survival times).}

\item{method}{\code{"schoenfeld"} (default), \code{"freedman"} (log-rank, equal allocation only), \code{"lakatos"}
(log-rank only), \code{"simulation"} (every type; see Details) or \code{"royston_parmar"} (\code{type = "rmst"} only, and
its default).}

\item{alpha}{Type I error of the test.}

\item{sides}{2 (two-sided test, the default) or 1.}

\item{ratio}{Allocation ratio: subjects in the experimental group per subject in the control group.}

\item{accrual}{Length of the period of uniform entry of the subjects.}

\item{followup}{Further follow-up after the end of entry; the analysis is at \code{accrual + followup}.}

\item{survival}{The hazard of the compared event in the control group: a single number (a constant hazard rate), or a list
with one of \code{rate} (with \code{cut}, the start times of the pieces of a piecewise-constant hazard, the first 0),
\code{median} (the median time of an exponential distribution), or \code{time} and \code{surv} (survival probabilities at
increasing times; the hazard is constant between them). With \code{sd_x}: the hazard of the whole sample (with
\code{method = "simulation"}: the hazard of a subject whose covariate equals its mean, 0).}

\item{competing}{For \code{type = "cause_specific"} and \code{"subdistribution"}: the hazard of the competing cause, in the
same forms as \code{survival}; it is the same in both groups (and, with \code{strata}, in every stratum).}

\item{prob_event}{The probability that a subject has an event of the compared cause by the analysis, given directly instead
of \code{survival}: one value (both groups) or two (control, experimental); with \code{sd_x}, one value (the whole
sample).}

\item{loss}{Constant hazard of loss to follow-up (not with \code{type = "subdistribution"}, except with
\code{method = "simulation"}, where loss is an independent censoring time; with \code{type = "rmst"} it censors the
subjects drawn to estimate \eqn{\phi}).}

\item{noncompliance, dropin}{\code{method = "lakatos"} or \code{"simulation"} only (not with \code{type = "subdistribution"}
or \code{sd_x}): constant hazards of moving from the experimental treatment to the
control treatment (noncompliance) and from the control treatment to the experimental treatment (drop-in).}

\item{hr_times}{\code{method = "lakatos"} or \code{"simulation"}, or \code{type = "rmst"}, only: start times of the pieces of a hazard ratio that changes with time (the first
0), one per value of \code{hr}.}

\item{strata}{\code{method = "lakatos"} or \code{"simulation"} only (not with \code{sd_x}): a list with \code{share} (the proportions of the strata, summing to 1) and
\code{survival} (a list with the control hazard of each stratum, in the forms of \code{survival}); the test is the
stratified log-rank test (with \code{method = "simulation"}: the stratified form of \code{test}).}

\item{rho}{\code{type = "subdistribution"} only: correlation between the group and another covariate of the model; the
number of events is multiplied by \eqn{1/(1 - \rho^2)} (Latouche et al. 2004, eq. 5). With \code{method = "simulation"}
that covariate is simulated (normal, correlation \code{rho} with the group, no effect) and enters the Fine-Gray model.}

\item{sd_x}{\code{type = "cox"} only: the standard deviation of a covariate that is not two groups (for example a dose or a
laboratory value). \code{hr} is then the hazard ratio for a one-unit change of the covariate, the number of events is
\eqn{(z_{1-\alpha/s} + z_{1-\beta})^2 / (\sigma^2 \log^2 \Delta)} (Hsieh and Lavori 2000, eq. 2), and \code{survival} (or a single
\code{prob_event}) describes the whole sample. \code{ratio} does not apply and the result has no group sizes.}

\item{r2}{\code{type = "cox"} only: the squared multiple correlation \eqn{R^2} of the compared covariate (the group, or the
covariate of \code{sd_x}) with the other covariates of the model; the number of events is multiplied by the variance
inflation factor \eqn{1/(1 - R^2)} (Hsieh and Lavori 2000). With \code{method = "simulation"} one other covariate is
simulated (normal, correlation \eqn{\sqrt{R^2}} with the compared covariate, no effect) and enters the Cox model.}

\item{integration}{The probability of an event under uniform entry: \code{"exact"} (exact integral over the entry period) or
\code{"simpson"} (Simpson's rule of Schoenfeld 1983, eq. 2, which reproduces published tables).}

\item{intervals}{\code{method = "lakatos"} only: number of intervals of equal length into which the trial is divided (with
\code{method = "simulation"} it is used only for the Lakatos value printed for comparison). It is checked in every call, as are
\code{nsim}, \code{phi_size} and \code{phi_reps}.}

\item{test}{\code{method = "simulation"} only: the analysis of each simulated trial. \code{"logrank"} (log-rank test),
\code{"cox_score"} (score test of the Cox model), \code{"cox_wald"} (Wald test of the Cox model, Efron ties, as
\code{\link{cox}}), \code{"gray"} (Gray's test) or \code{"fg_wald"} (Wald test of the Fine-Gray model with the robust
variance, as \code{\link{fg}}). The default is the test of the closed form: \code{"logrank"} for \code{type = "logrank"}
and \code{"cause_specific"}, \code{"cox_wald"} for \code{"cox"}, \code{"fg_wald"} for \code{"subdistribution"}. Types
\code{"logrank"}, \code{"cox"} and \code{"cause_specific"} take the first three (with \code{sd_x}: the two Cox tests),
\code{"subdistribution"} the last two; with \code{r2} or \code{rho} only the regression tests apply. \code{type = "rmst"}
takes only \code{"rmst"} (its default): the difference of the restricted means at \code{tau} divided by its standard error,
each group estimated by \code{rmst_estimator} (Royston and Parmar 2013, eq. 6-7).}

\item{nsim}{\code{method = "simulation"} only: number of simulated trials (10 to \eqn{10^7}; default 1000).}

\item{seed, rng}{\code{method = "simulation"} and \code{"royston_parmar"} only: random numbers, as in \code{\link{fg}}. \code{rng = "R"} (default) uses
R's generator (\code{seed = NULL}: \code{set.seed()} before the call governs the result; a number gives the same result on
every call and leaves the session's generator as it was); \code{rng = "core"} uses the generator of the C++ core and needs a
whole number as \code{seed}.}

\item{tau}{\code{type = "rmst"} only (needed): the horizon of the restricted mean, a number in \code{(0, accrual + followup]};
several such numbers, of which the one with the smallest number of subjects (\code{sample_size_surv()}) or the largest
power (\code{power_surv()}) is used, the design value \eqn{t_{des}} of Royston and Parmar (2013); or \code{"optimal"}: the
same choice among 51 equally spaced values from \code{followup} (the shortest follow-up) to \code{accrual + followup} (the
longest), the range stated by Royston and Parmar (2013).}

\item{rmst_estimator}{\code{type = "rmst"} only: how the restricted mean of each group and its standard error are estimated
in the analysis: \code{"rp"} (default; a Royston-Parmar model on the cumulative-hazard scale with 3 degrees of freedom
fitted to each group, as \code{\link{parsurv}(baseline = "rp", df = 3)}, standard error by the delta method; the choice of
Royston and Parmar 2013) or \code{"km"} (integral of the Kaplan-Meier curve, as \code{\link{rmst}}, variance of Klein and
Moeschberger 2003, sec. 4.5).}

\item{phi_size, phi_reps}{\code{method = "royston_parmar"}: number of subjects per group in each Monte Carlo draw used to
estimate the inflation factors \eqn{\phi} and number of draws (defaults 10000 and 50, those of Royston and Parmar 2013).}

\item{design}{a group-sequential design made by \code{\link{gs_design}}: the number of analyses, their information
fractions, the spending functions, the futility rule and the margin are those of \code{design}, and \code{sample_size_surv()}
returns the group-sequential design (a \code{SurvXGSDesign}) for the \code{hr}, \code{power}, \code{ratio},
\code{survival}, \code{accrual}, \code{followup}, \code{loss} and \code{integration} given here (those not given
are those of \code{design}; \code{alpha} and \code{sides} are those of \code{design} unless \code{alpha} is given, and
\code{sides} cannot differ). \code{power_surv()} gives the power of the planned boundaries for \code{n} subjects or
\code{events} final events. Only the log-rank design with proportional hazards is available with \code{design}; arguments
that belong to other types or methods (\code{type}, \code{method}, \code{competing}, \code{prob_event}, ...) stop.}

\item{n}{Total number of subjects (both groups); one value or several (one row of the result per value).}

\item{events}{Total number of events of the compared cause, instead of \code{n} (\code{power_surv()} only; not with
\code{method = "lakatos"} or \code{"simulation"}, nor with \code{type = "rmst"}).}

\item{...}{Arguments of \code{power_surv()} other than \code{n} and \code{events}.}
}
\value{
An S7 object of class \code{SurvXPower}. Slot \code{result} is a data frame with one row per value of \code{power}
  or \code{n}: \code{power}, \code{events}, \code{n_total}, \code{n_control}, \code{n_experimental} (not rounded), the
  probabilities of an event \code{prob_control}, \code{prob_experimental}, \code{prob_event} (averaged over the groups), and
  for \code{method = "simulation"} also \code{power_se}, \code{events_q1}, \code{events_median}, \code{events_q3},
  \code{failed} (trials whose analysis failed) and \code{closed_form} (the power, or for \code{sample_size_surv()} the total
  number of subjects, of the closed form for the same design; \code{NA} when none applies), \code{events} being the mean per
  trial and \code{prob_control}, \code{prob_experimental} \code{NA}; the settings keep \code{test}, \code{nsim} and the seed
  used. With \code{type = "rmst"} also \code{power_se} (\code{power_surv()}) and \code{n_se} (\code{sample_size_surv()}),
  Monte Carlo standard errors from the draws of \eqn{\phi}, and \code{tau}, \code{rmst_control}, \code{rmst_experimental},
  \code{rmst_difference}, \code{rsdst_control}, \code{rsdst_experimental}, \code{phi_control}, \code{phi_experimental},
  \code{failed} (draws whose estimate failed); with \code{method = "simulation"} also \code{tau}; with \code{tau = "optimal"}
  slot \code{details} holds the grid (\code{tau}, \code{rmst_difference}, the factors, \code{n_total}, \code{n_se},
  \code{power}, \code{power_se}). For \code{sample_size_surv()} the numbers rounded up (\code{events_rounded}, \code{n_control_rounded},
  \code{n_experimental_rounded}, \code{n_total_rounded}, each group rounded up separately). With \code{sd_x} there are
  no groups: \code{n_control}, \code{n_experimental} and their rounded values are \code{NA}, and \code{n_total_rounded} is
  \code{n_total} rounded up. For \code{method = "lakatos"},
  slot \code{details} holds the state probabilities of the model at the end of every interval. \code{print()},
  \code{summary()}, \code{as.data.frame()}, \code{plot()} (\code{what = "n"}: power against the total number of subjects;
  \code{what = "hr"}: power against the hazard ratio; \code{what = "size_hr"} and \code{what = "size_power"}: the number of
  subjects (or events) needed against the hazard ratio and against the power, for the closed-form methods; \code{title},
  \code{subtitle}, \code{xlab} and \code{ylab} replace the texts of the figure and \code{NULL} removes one; \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer) and \code{autoplot()} (with \pkg{ggplot2}) apply.
}
\description{
\code{sample_size_surv()} gives the number of events and of subjects needed to detect a hazard ratio with a given power;
\code{power_surv()} gives the power for a given total number of subjects (or of events). Both compare two groups (an
experimental group and a control group), or test one covariate of a Cox model (\code{sd_x}), and cover:
\itemize{
  \item \code{type = "logrank"}: the log-rank test, by the formula of Schoenfeld (1983, eq. 1), the formula of Freedman (1982,
    formula 2) or the Markov model of Lakatos (1988);
  \item \code{type = "cox"}: the score test of the Cox model (Schoenfeld 1983, eq. 1), also for a covariate that is not two
    groups (\code{sd_x}) and with adjustment for correlated covariates (\code{r2}; Hsieh and Lavori 2000, eq. 2);
  \item \code{type = "cause_specific"}: the cause-specific hazard of one cause in the presence of a competing cause
    (Pintilie 2002, eq. 3-7);
  \item \code{type = "subdistribution"}: the subdistribution hazard of one cause (Latouche, Porcher and Chevret 2004, eq. 4-5);
  \item \code{type = "rmst"}: the difference of the restricted mean survival times of the two groups at a horizon
    \code{tau} (Royston and Parmar 2013, eq. 3-5), also when the hazard ratio changes with time.
}
With \code{method = "simulation"} every type is computed instead by simulating the trial many times and analysing each
simulated trial with the planned test (\code{test}); the power is the proportion of trials in which the test rejects.

\strong{Use it when} a trial or a cohort study with a time-to-event outcome is being planned: how many events and
subjects are needed for a given power, or what power a given size gives, for a two-group comparison by the log-rank test,
a Cox model, a cause-specific hazard or a subdistribution hazard, or for the effect of one covariate (a dose, a laboratory
value) in a Cox model, possibly adjusted for other covariates; or when the trial will compare the restricted mean survival
times (\code{type = "rmst"}), for example because the hazards are not expected to be proportional.

\strong{Use something else when} the analysis will compare the risk at one time or the restricted mean time lost to one
cause under competing risks: no formula here covers them, and a simulation of the planned analysis (fitting
\code{\link{fixed_time_test}} or \code{\link{rmtl}} to simulated data) is the usual approach. After the trial, the power
of the observed data ("post hoc power") is not informative: report the estimate and its confidence interval instead.
A trial with several planned analyses and early stopping needs \code{\link{gs_design}} (also available as \code{design = }).
}
\details{
Schoenfeld (1983, eq. 1) gives the number of events \eqn{d = (z_{1-\alpha/s} + z_{1-\beta})^2 / (p(1-p) \log^2 \Delta)} with
\eqn{p} the proportion of subjects in one group and \eqn{\Delta} the hazard ratio; Freedman (1982, formula 2) gives
\eqn{d = (z_{1-\alpha/s} + z_{1-\beta})^2 (1 + \Delta)^2 / (1 - \Delta)^2} for equal groups. The total number of subjects is
\eqn{n = d / P}, with \eqn{P} the probability of an event of the compared cause by the analysis averaged over the two groups
(Freedman 1982, formula 3; Pintilie 2002, eq. 5-7; Latouche et al. 2004, eq. 4). \eqn{P} is computed from the hazards of
the control group, the hazard ratio, \code{loss}, \code{accrual} and \code{followup}, exactly or by Simpson's rule (Schoenfeld
1983, sec. 2.1), or given in \code{prob_event}. For the subdistribution hazard, the cumulative incidence of the experimental
group is \eqn{1 - (1 - F_0)^{\Delta}} with \eqn{F_0} that of the control group (Latouche et al. 2004).

Hsieh and Lavori (2000, eq. 2) replace \eqn{p(1-p)}, the variance of a two-group indicator, by the variance \eqn{\sigma^2}
of any covariate (\code{sd_x}); the total number of subjects is the number of events divided by the probability of an event in
the whole sample. When the analysis adjusts for other covariates correlated with the compared one, the events are multiplied
by \eqn{1/(1 - R^2)} (\code{r2}), as Latouche et al. (2004, eq. 5) do with \eqn{1/(1 - \rho^2)} for the subdistribution hazard
(\code{rho}).

The model of Lakatos (1988) follows the proportion of subjects of each group who are alive on the experimental treatment,
alive on the control treatment, dead or lost, through short intervals; it allows loss to follow-up, noncompliance, drop-in,
a hazard ratio that changes with time (non-proportional hazards), staggered entry and strata. The number of deaths is
eq. (7) of the paper; it does not assume proportional hazards or equal numbers at risk.

The closed forms assume proportional hazards; non-proportional hazards, noncompliance and drop-in are handled by
\code{method = "lakatos"} and \code{method = "simulation"} only.

With \code{method = "simulation"} each trial is generated from the cause-specific hazards (Beyersmann et al. 2009,
sec. 3.2; Beyersmann, Allignol and Schumacher 2012, sec. 3.2): subjects enter uniformly over \code{accrual}, are allocated
in the ratio \code{ratio}, have their event times drawn by inversion of the piecewise-constant cumulative hazard and their
cause in proportion to the cause-specific hazards, and are censored by loss to follow-up and at the analysis
(\code{accrual + followup}). Noncompliance and drop-in move a subject between the hazards of the two groups, as in the
Markov model of Lakatos (1988). For \code{type = "subdistribution"} the experimental group is generated from its cumulative
incidence \eqn{1 - (1 - F_0)^{\Delta}} by the mixture of Fine and Gray (1999, sec. 5), its competing events from the
conditional distribution of those of the control group. With \code{sd_x} the covariate is normal with mean 0. Each trial is
analysed with \code{test}; a trial whose analysis fails (no events, no convergence) counts as not rejected and is reported.
The power has the Monte Carlo standard error \eqn{\sqrt{p(1-p)/nsim}}. For \code{sample_size_surv()} the number of
subjects is searched (doubling or halving from the closed-form value, then bisection) as the smallest one whose simulated
power reaches \code{power}, every step with the same simulated trials. The closed form of the same design (Schoenfeld,
Pintilie, Latouche, Hsieh and Lavori, or Lakatos when the design has features only that model covers) is given for
comparison in \code{closed_form}.

With \code{type = "rmst"} (Royston and Parmar 2013) the effect is the difference \eqn{\Delta = \mu_1 - \mu_0} of the
restricted mean survival times \eqn{\mu_j = \int_0^\tau S_j(t) dt} (eq. 1); the restricted standard deviation of
\eqn{\min(T, \tau)} is \eqn{\{2\int_0^\tau t S_j(t) dt - \mu_j^2\}^{1/2}} (eq. 2), both in closed form for the
piecewise-constant hazards of \code{survival} (Appendix of the paper). The number of subjects is that of a comparison of two
means, \eqn{n = (1 + r)(z_{1-\alpha/s} + z_{1-\beta})^2 (\sigma_0^2 + \sigma_1^2 / r) / \Delta^2} with \eqn{r} =
\code{ratio} (eq. 3), where \eqn{\sigma_j} is the restricted standard deviation multiplied by a factor \eqn{\phi_j \ge 1}
for the censoring before \eqn{\tau} (eq. 4-5). \eqn{\phi_j} is estimated by Monte Carlo as in the paper: \code{phi_reps}
samples of \code{phi_size} subjects of each group are drawn with the design's entry, follow-up and loss, the restricted mean
and its standard error are estimated by \code{rmst_estimator}, and \eqn{\phi_j^2 = m\,SE^2 / RSDST_j^2}; \code{n_total} is
the mean over the draws and \code{n_se} its Monte Carlo standard error. Every horizon of \code{tau = "optimal"} is evaluated
on the same draws (the paper smooths the curve of \eqn{n} against \eqn{\tau} instead); slot \code{details} keeps the
grid. \code{events} is the expected number of events (both groups) by the analysis.
}
\section{Interpreting the result}{

\code{events} is the number of events of the compared cause that the analysis needs; it is what determines the power of
the log-rank and Cox tests, so a trial is usually run until this number of events is reached. \code{n_total} is the number
of subjects expected to produce those events under the assumed hazards, entry and follow-up; \code{prob_event} is the
assumed proportion of subjects with an event by the analysis. The rounded numbers are the ones to report (each group
rounded up). The answer is only as good as the assumed control hazard, hazard ratio and loss: try a range of values
(\code{power} and \code{n} accept several values; \code{plot()} draws the first row). How to read the figures: the curve is
the power (or the size needed) computed for the same design with one quantity changed, the filled point is the design as
planned, the dotted horizontal line is its power and the dotted vertical line (hazard ratio axis, logarithmic) is no effect;
the power rises steeply at first and then flattens, so beyond the flat part more subjects buy little; the size needed grows
quickly as the hazard ratio approaches 1 or the power approaches 1. With
\code{method = "simulation"} the power is an estimate: \code{power_se} is its Monte Carlo standard error (about 0.013 at
power 0.8 with 1000 trials; increase \code{nsim} to make it smaller), \code{events} is the mean number of events per trial
and \code{events_q1}, \code{events_median}, \code{events_q3} show their spread; a simulated power clearly below
\code{closed_form} means that the approximation of the closed form is optimistic for this design. With \code{type = "rmst"}
the trial is planned on \code{n_total} subjects (not on a number of events) and analysed at \code{tau}: \code{rmst_control},
\code{rmst_experimental} and \code{rmst_difference} are the expected restricted means (for example the expected years lived
in the first \code{tau} years), \code{phi_control} and \code{phi_experimental} show how much censoring before \code{tau}
inflates their variance (close to 1 when every subject is followed beyond \code{tau}), and \code{n_se} (or
\code{power_se}) the Monte Carlo error of the factors.
}

\section{Assumptions and how to check them}{

\describe{
  \item{Proportional hazards}{the Schoenfeld and Freedman formulas assume a constant hazard ratio; for an effect that
    starts late or fades, use \code{method = "lakatos"} or \code{"simulation"} with \code{hr_times}.}
  \item{Simulated data}{\code{method = "simulation"} assumes piecewise-constant hazards in the time since entry, uniform
    entry, a normal covariate for \code{sd_x}, and a normal adjusting covariate without effect for \code{r2} and \code{rho};
    the result describes the planned test only when the trial is analysed with that test.}
  \item{Assumed hazards}{the control hazard (\code{survival}), the competing hazard and the loss rate come from earlier
    studies; a lower event rate than assumed raises the number of subjects needed for the same number of events.}
  \item{Covariate of \code{sd_x}}{proportional hazards in the full model; the formula assumes nothing about the
    distribution of the covariate or of the survival times (Hsieh and Lavori 2000), and is accurate for small effects per
    standard deviation. \code{r2} is taken from earlier data (the \eqn{R^2} of the regression of the covariate on the others).}
  \item{Uniform entry}{subjects enter uniformly over \code{accrual}; otherwise give \code{prob_event} directly.}
  \item{Restricted means (\code{type = "rmst"})}{the normal approximation of the difference of the estimated restricted means
    (Royston and Parmar 2013, eq. 3, 7); the analysis uses the planned \code{rmst_estimator} and the planned \code{tau}, which
    must not exceed the follow-up of the trial; no assumption of proportional hazards is made.}
  \item{Competing risks}{with \code{type = "cause_specific"} the competing hazard is the same in both groups; with
    \code{"subdistribution"} the experimental incidence is \eqn{1 - (1 - F_0)^{\Delta}}.}
}
}

\section{Messages and common problems}{

\itemize{
  \item With \code{design}: "'design' must be the result of gs_design()"; "'design' is a group-sequential design of the
    log-rank statistic with proportional hazards; ... cannot be combined with it"; "'sides' differs from that of 'design'".
    "unknown or unnamed arguments" and "with 'design', 'hr' (or 'n', 'events') must be one number" (\code{power_surv()}).
    "'design' is an equivalence design ...": an equivalence design (\code{gs_design(equivalence = )}) is not accepted; change it in \code{gs_design()}.
  \item "'power' must be larger than the type I error in the direction of the effect (alpha / sides)": such a power is reached without any effect.
  \item "no event of the compared cause can occur by the analysis": the hazards, \code{accrual} and \code{followup} give a probability of 0.
  \item "'hr' must differ from 1": there is no difference to detect.
  \item "a hazard ratio that changes with time ... needs method = "lakatos" or "simulation""; "'noncompliance', 'dropin'
    and 'strata' need method = "lakatos" or "simulation""; "type = ... is computed by method = "schoenfeld" only (...) or by
    method = "simulation"".
  \item \code{method = "simulation"}: "test = ... does not apply to type = ..."; "test = ... cannot adjust for the
    correlated covariate of 'r2'"; "test = "fg_wald" has no strata"; "'noncompliance' and 'dropin' ... are not available with
    type = "subdistribution"" (or "with 'sd_x'"); "method = "simulation" generates the trials from 'survival' (or 'strata')
    and 'followup'"; "'events' cannot be given with method = "simulation""; "'nsim' must be a whole number between 10 and
    1e7"; "rng = "core" needs a whole number as seed"; "'test' is used with method = "simulation" only"; "no number of
    subjects up to 2^24 reaches the requested power in the simulation".
  \item "method = "freedman" is defined for equal groups (ratio = 1) only".
  \item "'sd_x' (a covariate that is not two groups) is available for type = "cox" ... only"; "'r2' ... is available for
    type = "cox" ... only; for type = "subdistribution" use 'rho'"; "'ratio' has no meaning with 'sd_x'"; "with 'sd_x',
    'prob_event' is one probability".
  \item "'loss' is not available for type = "subdistribution"": give the probability of an event in \code{prob_event}.
  \item \code{type = "rmst"}: "type = "rmst" needs 'tau' ..."; "'tau' must not exceed accrual + followup"; "'tau' must be
    positive numbers or "optimal""; "type = "rmst" is computed by method = "royston_parmar" (Royston & Parmar 2013) or by
    method = "simulation""; "'competing' (or 'strata', 'sd_x', 'r2', 'rho', 'prob_event', 'noncompliance', 'dropin') is not
    available with type = "rmst": ..."; "type = "rmst" needs the survival of the control group in 'survival' and
    'followup'"; "'events' cannot be given with type = "rmst" ..."; "the two groups have the same restricted mean survival
    time at tau"; "'phi_size' (or 'phi_reps') must be a whole number between ..."; "every Monte Carlo draw of the variance
    inflation failed ...". Elsewhere: "method = "royston_parmar" is the method of type = "rmst" ..."; "'tau' is used with
    type = "rmst" only".
  \item "give exactly one of 'n' and 'events'" (\code{power_surv()}); "'events' cannot be given with method = "lakatos"".
  \item Arguments outside their range ("'alpha' must be between 0 and 1", "'sides' must be 1 or 2", "'rho' must be between
    -1 and 1 (exclusive)", "'r2' must be >= 0 and < 1") are refused with the name of the argument.
}
}

\section{Works with}{

\code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{autoplot} and \code{sx_references(x)}. With
\code{design = } the result is a \code{SurvXGSDesign}, whose methods are those of \code{\link{gs_design}}. The planned
analysis is run with \code{\link{logrank_test}}, \code{\link{cox}}, \code{\link{csc}} or \code{\link{fg}}, and for
\code{type = "rmst"} with \code{\link{parsurv}(baseline = "rp", df = 3)} and \code{predict(type = "rmst")} in each group,
or with \code{\link{rmst}}. It is a design
calculation, not a fitted model: \code{predict}, \code{coef} and the evaluators refuse it with a message.
}

\section{Validation}{

Schoenfeld sample sizes agree with \code{rpact::getSampleSizeSurvival} to \eqn{3 \times 10^{-12}} on 96 designs and with
\code{gsDesign::nSurv} and \code{gsDesign::nEvents} to rounding error; Freedman sample sizes with \code{gsDesign::nSurv}
and \code{powerSurvEpi::ssizeCT.default}. Powers differ from \code{rpact::getPowerSurvival} by up to \eqn{1.4 \times
10^{-4}} because \code{rpact} adds the probability of rejecting in the wrong direction; without that term they agree to
\eqn{10^{-16}}. The Lakatos model reproduces the example of the paper (102 deaths, 139 subjects); the cause-specific and
subdistribution formulas agree with independent code to \eqn{5 \times 10^{-13}}. With \code{sd_x} and \code{r2} the numbers
of subjects equal those of \code{powerSurvEpi::ssizeEpiCont} in 96 of 96 designs and the powers those of
\code{powerEpiCont} to \eqn{4 \times 10^{-16}}; the example of Hsieh and Lavori (2000) is reproduced up to the rounding of
the paper; in a Monte Carlo with \code{\link{cox}} the simulated power was 0.76 to 0.80 for a designed 0.80, the shortfall
growing with the effect per standard deviation as the formula is a small-effect approximation. With
\code{method = "simulation"} (2000 trials per design) the simulated powers agree with the closed forms and the Lakatos model
and with an independent simulation analysed with \pkg{survival} and \pkg{cmprsk} within Monte Carlo error (largest |z| 1.84 in
15 comparisons), the mean events equal n times the exact probability of an event, and the type I error of every test at
hazard ratio 1 is 0.047 to 0.054 (20000 trials). With \code{type = "rmst"} the closed forms of the restricted mean and
standard deviation agree with numerical integrals to \eqn{2 \times 10^{-14}}; Table 1 of Royston and Parmar (2013) is
reproduced (14 designs: numbers of subjects within 4, horizons within 0.3 years); the Royston-Parmar estimator of each group
equals \code{rstpm2::stpm2(df = 3)} (estimates \eqn{2 \times 10^{-8}}, standard errors \eqn{10^{-6}}) and the Kaplan-Meier
test equals \code{survRM2::rmst2}; \eqn{\phi} agrees with an independent implementation within Monte Carlo error (14 to 19
times faster); the simulated power at the designed size is 88.7 to 91.0 percent for 90, and the type I error 0.049 to 0.054
(10000 trials), as for independent code.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
# events and subjects for a hazard ratio of 0.7, 2 years of entry and 3 more years of follow-up,
# median survival of 4 years in the control group
sample_size_surv(power = 0.8, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
power_surv(n = c(400, 600), hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
# the example of Lakatos (1988): loss, noncompliance and drop-in
sample_size_surv(power = 0.9, hr = log(1 - 0.3935) / log(1 - 0.6321), method = "lakatos",
                 followup = 2, survival = -log(1 - 0.6321), loss = -log(1 - 0.03),
                 noncompliance = -log(1 - 0.04), dropin = -log(1 - 0.05), intervals = 20)
# subdistribution hazard ratio 0.6 with a competing cause
sample_size_surv(power = 0.8, hr = 0.6, type = "subdistribution", followup = 5,
                 survival = 0.1, competing = 0.05)
# a continuous covariate (Hsieh and Lavori 2000, example): standard deviation 0.3126, log
# hazard ratio 1 per unit, one-sided alpha 0.05, power 0.8, death rate 0.738, R-squared
# 0.1837 with the other covariates
sample_size_surv(power = 0.8, hr = exp(1), type = "cox", sd_x = 0.3126, sides = 1,
                 prob_event = 0.738, r2 = 0.1837)
# the power of the first design by simulation of 500 trials analysed with the Wald test
# of the Cox model
power_surv(n = 562, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4),
           method = "simulation", test = "cox_wald", nsim = 500, seed = 1)
# restricted mean survival time at 7.5 years, 5 years of entry and 3 more years of
# follow-up: the proportional-hazards design of Royston and Parmar (2013), GOG111
# control hazards
gog <- list(rate = c(0.264, 0.385, 0.425, 0.372, 0.320, 0.280, 0.261, 0.245), cut = 0:7)
sample_size_surv(power = 0.9, hr = 0.71, type = "rmst", survival = gog, accrual = 5,
                 followup = 3, tau = 7.5, seed = 2013)
}
\references{
Schoenfeld DA (1983). Biometrics 39:499-503. Freedman LS (1982). Statistics in Medicine 1:121-129. Lakatos E
  (1988). Biometrics 44:229-241. Pintilie M (2002). Statistics in Medicine 21:3317-3324. Latouche A, Porcher R, Chevret S
  (2004). Statistics in Medicine 23:3263-3274. Hsieh FY, Lavori PW (2000). Controlled Clinical Trials 21:552-560.
  Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009). Statistics in Medicine 28:956-971. Beyersmann J, Allignol A,
  Schumacher M (2012). Competing Risks and Multistate Models with R. Springer. Fine JP, Gray RJ (1999). Journal of the
  American Statistical Association 94:496-509. Royston P, Parmar MKB (2013). BMC Medical Research Methodology 13:152.
  Royston P, Parmar MKB (2002). Statistics in Medicine 21:2175-2197.
  All references: \code{sx_references("sample_size_surv")}.
}
\seealso{
\code{\link{logrank_test}}, \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{rmst}},
  \code{\link{parsurv}}
}
