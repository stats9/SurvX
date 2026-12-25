#' Sample size and power of a comparison of survival or of a competing risk
#'
#' @description
#' \code{sample_size_surv()} gives the number of events and of subjects needed to detect a hazard ratio with a given power;
#' \code{power_surv()} gives the power for a given total number of subjects (or of events). Both compare two groups (an
#' experimental group and a control group), or test one covariate of a Cox model (\code{sd_x}), and cover:
#' \itemize{
#'   \item \code{type = "logrank"}: the log-rank test, by the formula of Schoenfeld (1983, eq. 1), the formula of Freedman (1982,
#'     formula 2) or the Markov model of Lakatos (1988);
#'   \item \code{type = "cox"}: the score test of the Cox model (Schoenfeld 1983, eq. 1), also for a covariate that is not two
#'     groups (\code{sd_x}) and with adjustment for correlated covariates (\code{r2}; Hsieh and Lavori 2000, eq. 2);
#'   \item \code{type = "cause_specific"}: the cause-specific hazard of one cause in the presence of a competing cause
#'     (Pintilie 2002, eq. 3-7);
#'   \item \code{type = "subdistribution"}: the subdistribution hazard of one cause (Latouche, Porcher and Chevret 2004, eq. 4-5);
#'   \item \code{type = "rmst"}: the difference of the restricted mean survival times of the two groups at a horizon
#'     \code{tau} (Royston and Parmar 2013, eq. 3-5), also when the hazard ratio changes with time.
#' }
#' With \code{method = "simulation"} every type is computed instead by simulating the trial many times and analysing each
#' simulated trial with the planned test (\code{test}); the power is the proportion of trials in which the test rejects.
#'
#' \strong{Use it when} a trial or a cohort study with a time-to-event outcome is being planned: how many events and
#' subjects are needed for a given power, or what power a given size gives, for a two-group comparison by the log-rank test,
#' a Cox model, a cause-specific hazard or a subdistribution hazard, or for the effect of one covariate (a dose, a laboratory
#' value) in a Cox model, possibly adjusted for other covariates; or when the trial will compare the restricted mean survival
#' times (\code{type = "rmst"}), for example because the hazards are not expected to be proportional.
#'
#' \strong{Use something else when} the analysis will compare the risk at one time or the restricted mean time lost to one
#' cause under competing risks: no formula here covers them, and a simulation of the planned analysis (fitting
#' \code{\link{fixed_time_test}} or \code{\link{rmtl}} to simulated data) is the usual approach. After the trial, the power
#' of the observed data ("post hoc power") is not informative: report the estimate and its confidence interval instead.
#' A trial with several planned analyses and early stopping needs \code{\link{gs_design}} (also available as \code{design = }).
#'
#' @param n Total number of subjects (both groups); one value or several (one row of the result per value).
#' @param power Power of the test; one value or several.
#' @param events Total number of events of the compared cause, instead of \code{n} (\code{power_surv()} only; not with
#'   \code{method = "lakatos"} or \code{"simulation"}, nor with \code{type = "rmst"}).
#' @param hr Hazard ratio of the experimental group to the control group (the subdistribution hazard ratio for
#'   \code{type = "subdistribution"}, the cause-specific hazard ratio of the compared cause for \code{"cause_specific"}). With
#'   \code{method = "lakatos"} or \code{"simulation"}, and with \code{type = "rmst"}, it may change with time: several values
#'   with their start times in \code{hr_times}. With \code{type = "rmst"} it defines the survival of the experimental group,
#'   \eqn{S_1(t) = \exp\{-\int_0^t \Delta(u) h_0(u) du\}}. With
#'   \code{sd_x}: the hazard ratio for a one-unit change of the covariate.
#' @param type What is compared: \code{"logrank"}, \code{"cox"}, \code{"cause_specific"}, \code{"subdistribution"} or
#'   \code{"rmst"} (restricted mean survival times).
#' @param method \code{"schoenfeld"} (default), \code{"freedman"} (log-rank, equal allocation only), \code{"lakatos"}
#'   (log-rank only), \code{"simulation"} (every type; see Details) or \code{"royston_parmar"} (\code{type = "rmst"} only, and
#'   its default).
#' @param alpha Type I error of the test.
#' @param sides 2 (two-sided test, the default) or 1.
#' @param ratio Allocation ratio: subjects in the experimental group per subject in the control group.
#' @param accrual Length of the period of uniform entry of the subjects.
#' @param followup Further follow-up after the end of entry; the analysis is at \code{accrual + followup}.
#' @param survival The hazard of the compared event in the control group: a single number (a constant hazard rate), or a list
#'   with one of \code{rate} (with \code{cut}, the start times of the pieces of a piecewise-constant hazard, the first 0),
#'   \code{median} (the median time of an exponential distribution), or \code{time} and \code{surv} (survival probabilities at
#'   increasing times; the hazard is constant between them). With \code{sd_x}: the hazard of the whole sample (with
#'   \code{method = "simulation"}: the hazard of a subject whose covariate equals its mean, 0).
#' @param competing For \code{type = "cause_specific"} and \code{"subdistribution"}: the hazard of the competing cause, in the
#'   same forms as \code{survival}; it is the same in both groups (and, with \code{strata}, in every stratum).
#' @param prob_event The probability that a subject has an event of the compared cause by the analysis, given directly instead
#'   of \code{survival}: one value (both groups) or two (control, experimental); with \code{sd_x}, one value (the whole
#'   sample).
#' @param loss Constant hazard of loss to follow-up (not with \code{type = "subdistribution"}, except with
#'   \code{method = "simulation"}, where loss is an independent censoring time; with \code{type = "rmst"} it censors the
#'   subjects drawn to estimate \eqn{\phi}).
#' @param noncompliance,dropin \code{method = "lakatos"} or \code{"simulation"} only (not with \code{type = "subdistribution"}
#'   or \code{sd_x}): constant hazards of moving from the experimental treatment to the
#'   control treatment (noncompliance) and from the control treatment to the experimental treatment (drop-in).
#' @param hr_times \code{method = "lakatos"} or \code{"simulation"}, or \code{type = "rmst"}, only: start times of the pieces of a hazard ratio that changes with time (the first
#'   0), one per value of \code{hr}.
#' @param strata \code{method = "lakatos"} or \code{"simulation"} only (not with \code{sd_x}): a list with \code{share} (the proportions of the strata, summing to 1) and
#'   \code{survival} (a list with the control hazard of each stratum, in the forms of \code{survival}); the test is the
#'   stratified log-rank test (with \code{method = "simulation"}: the stratified form of \code{test}).
#' @param rho \code{type = "subdistribution"} only: correlation between the group and another covariate of the model; the
#'   number of events is multiplied by \eqn{1/(1 - \rho^2)} (Latouche et al. 2004, eq. 5). With \code{method = "simulation"}
#'   that covariate is simulated (normal, correlation \code{rho} with the group, no effect) and enters the Fine-Gray model.
#' @param sd_x \code{type = "cox"} only: the standard deviation of a covariate that is not two groups (for example a dose or a
#'   laboratory value). \code{hr} is then the hazard ratio for a one-unit change of the covariate, the number of events is
#'   \eqn{(z_{1-\alpha/s} + z_{1-\beta})^2 / (\sigma^2 \log^2 \Delta)} (Hsieh and Lavori 2000, eq. 2), and \code{survival} (or a single
#'   \code{prob_event}) describes the whole sample. \code{ratio} does not apply and the result has no group sizes.
#' @param r2 \code{type = "cox"} only: the squared multiple correlation \eqn{R^2} of the compared covariate (the group, or the
#'   covariate of \code{sd_x}) with the other covariates of the model; the number of events is multiplied by the variance
#'   inflation factor \eqn{1/(1 - R^2)} (Hsieh and Lavori 2000). With \code{method = "simulation"} one other covariate is
#'   simulated (normal, correlation \eqn{\sqrt{R^2}} with the compared covariate, no effect) and enters the Cox model.
#' @param integration The probability of an event under uniform entry: \code{"exact"} (exact integral over the entry period) or
#'   \code{"simpson"} (Simpson's rule of Schoenfeld 1983, eq. 2, which reproduces published tables).
#' @param intervals \code{method = "lakatos"} only: number of intervals of equal length into which the trial is divided (with
#'   \code{method = "simulation"} it is used only for the Lakatos value printed for comparison). It is checked in every call, as are
#'   \code{nsim}, \code{phi_size} and \code{phi_reps}.
#' @param test \code{method = "simulation"} only: the analysis of each simulated trial. \code{"logrank"} (log-rank test),
#'   \code{"cox_score"} (score test of the Cox model), \code{"cox_wald"} (Wald test of the Cox model, Efron ties, as
#'   \code{\link{cox}}), \code{"gray"} (Gray's test) or \code{"fg_wald"} (Wald test of the Fine-Gray model with the robust
#'   variance, as \code{\link{fg}}). The default is the test of the closed form: \code{"logrank"} for \code{type = "logrank"}
#'   and \code{"cause_specific"}, \code{"cox_wald"} for \code{"cox"}, \code{"fg_wald"} for \code{"subdistribution"}. Types
#'   \code{"logrank"}, \code{"cox"} and \code{"cause_specific"} take the first three (with \code{sd_x}: the two Cox tests),
#'   \code{"subdistribution"} the last two; with \code{r2} or \code{rho} only the regression tests apply. \code{type = "rmst"}
#'   takes only \code{"rmst"} (its default): the difference of the restricted means at \code{tau} divided by its standard error,
#'   each group estimated by \code{rmst_estimator} (Royston and Parmar 2013, eq. 6-7).
#' @param nsim \code{method = "simulation"} only: number of simulated trials (10 to \eqn{10^7}; default 1000).
#' @param seed,rng \code{method = "simulation"} and \code{"royston_parmar"} only: random numbers, as in \code{\link{fg}}. \code{rng = "R"} (default) uses
#'   R's generator (\code{seed = NULL}: \code{set.seed()} before the call governs the result; a number gives the same result on
#'   every call and leaves the session's generator as it was); \code{rng = "core"} uses the generator of the C++ core and needs a
#'   whole number as \code{seed}.
#' @param tau \code{type = "rmst"} only (needed): the horizon of the restricted mean, a number in \code{(0, accrual + followup]};
#'   several such numbers, of which the one with the smallest number of subjects (\code{sample_size_surv()}) or the largest
#'   power (\code{power_surv()}) is used, the design value \eqn{t_{des}} of Royston and Parmar (2013); or \code{"optimal"}: the
#'   same choice among 51 equally spaced values from \code{followup} (the shortest follow-up) to \code{accrual + followup} (the
#'   longest), the range stated by Royston and Parmar (2013).
#' @param rmst_estimator \code{type = "rmst"} only: how the restricted mean of each group and its standard error are estimated
#'   in the analysis: \code{"rp"} (default; a Royston-Parmar model on the cumulative-hazard scale with 3 degrees of freedom
#'   fitted to each group, as \code{\link{parsurv}(baseline = "rp", df = 3)}, standard error by the delta method; the choice of
#'   Royston and Parmar 2013) or \code{"km"} (integral of the Kaplan-Meier curve, as \code{\link{rmst}}, variance of Klein and
#'   Moeschberger 2003, sec. 4.5).
#' @param phi_size,phi_reps \code{method = "royston_parmar"}: number of subjects per group in each Monte Carlo draw used to
#'   estimate the inflation factors \eqn{\phi} and number of draws (defaults 10000 and 50, those of Royston and Parmar 2013).
#' @param design a group-sequential design made by \code{\link{gs_design}}: the number of analyses, their information
#'   fractions, the spending functions, the futility rule and the margin are those of \code{design}, and \code{sample_size_surv()}
#'   returns the group-sequential design (a \code{SurvXGSDesign}) for the \code{hr}, \code{power}, \code{ratio},
#'   \code{survival}, \code{accrual}, \code{followup}, \code{loss} and \code{integration} given here (those not given
#'   are those of \code{design}; \code{alpha} and \code{sides} are those of \code{design} unless \code{alpha} is given, and
#'   \code{sides} cannot differ). \code{power_surv()} gives the power of the planned boundaries for \code{n} subjects or
#'   \code{events} final events. Only the log-rank design with proportional hazards is available with \code{design}; arguments
#'   that belong to other types or methods (\code{type}, \code{method}, \code{competing}, \code{prob_event}, ...) stop.
#' @param ... Arguments of \code{power_surv()} other than \code{n} and \code{events}.
#'
#' @details
#' Schoenfeld (1983, eq. 1) gives the number of events \eqn{d = (z_{1-\alpha/s} + z_{1-\beta})^2 / (p(1-p) \log^2 \Delta)} with
#' \eqn{p} the proportion of subjects in one group and \eqn{\Delta} the hazard ratio; Freedman (1982, formula 2) gives
#' \eqn{d = (z_{1-\alpha/s} + z_{1-\beta})^2 (1 + \Delta)^2 / (1 - \Delta)^2} for equal groups. The total number of subjects is
#' \eqn{n = d / P}, with \eqn{P} the probability of an event of the compared cause by the analysis averaged over the two groups
#' (Freedman 1982, formula 3; Pintilie 2002, eq. 5-7; Latouche et al. 2004, eq. 4). \eqn{P} is computed from the hazards of
#' the control group, the hazard ratio, \code{loss}, \code{accrual} and \code{followup}, exactly or by Simpson's rule (Schoenfeld
#' 1983, sec. 2.1), or given in \code{prob_event}. For the subdistribution hazard, the cumulative incidence of the experimental
#' group is \eqn{1 - (1 - F_0)^{\Delta}} with \eqn{F_0} that of the control group (Latouche et al. 2004).
#'
#' Hsieh and Lavori (2000, eq. 2) replace \eqn{p(1-p)}, the variance of a two-group indicator, by the variance \eqn{\sigma^2}
#' of any covariate (\code{sd_x}); the total number of subjects is the number of events divided by the probability of an event in
#' the whole sample. When the analysis adjusts for other covariates correlated with the compared one, the events are multiplied
#' by \eqn{1/(1 - R^2)} (\code{r2}), as Latouche et al. (2004, eq. 5) do with \eqn{1/(1 - \rho^2)} for the subdistribution hazard
#' (\code{rho}).
#'
#' The model of Lakatos (1988) follows the proportion of subjects of each group who are alive on the experimental treatment,
#' alive on the control treatment, dead or lost, through short intervals; it allows loss to follow-up, noncompliance, drop-in,
#' a hazard ratio that changes with time (non-proportional hazards), staggered entry and strata. The number of deaths is
#' eq. (7) of the paper; it does not assume proportional hazards or equal numbers at risk.
#'
#' The closed forms assume proportional hazards; non-proportional hazards, noncompliance and drop-in are handled by
#' \code{method = "lakatos"} and \code{method = "simulation"} only.
#'
#' With \code{method = "simulation"} each trial is generated from the cause-specific hazards (Beyersmann et al. 2009,
#' sec. 3.2; Beyersmann, Allignol and Schumacher 2012, sec. 3.2): subjects enter uniformly over \code{accrual}, are allocated
#' in the ratio \code{ratio}, have their event times drawn by inversion of the piecewise-constant cumulative hazard and their
#' cause in proportion to the cause-specific hazards, and are censored by loss to follow-up and at the analysis
#' (\code{accrual + followup}). Noncompliance and drop-in move a subject between the hazards of the two groups, as in the
#' Markov model of Lakatos (1988). For \code{type = "subdistribution"} the experimental group is generated from its cumulative
#' incidence \eqn{1 - (1 - F_0)^{\Delta}} by the mixture of Fine and Gray (1999, sec. 5), its competing events from the
#' conditional distribution of those of the control group. With \code{sd_x} the covariate is normal with mean 0. Each trial is
#' analysed with \code{test}; a trial whose analysis fails (no events, no convergence) counts as not rejected and is reported.
#' The power has the Monte Carlo standard error \eqn{\sqrt{p(1-p)/nsim}}. For \code{sample_size_surv()} the number of
#' subjects is searched (doubling or halving from the closed-form value, then bisection) as the smallest one whose simulated
#' power reaches \code{power}, every step with the same simulated trials. The closed form of the same design (Schoenfeld,
#' Pintilie, Latouche, Hsieh and Lavori, or Lakatos when the design has features only that model covers) is given for
#' comparison in \code{closed_form}.
#'
#' With \code{type = "rmst"} (Royston and Parmar 2013) the effect is the difference \eqn{\Delta = \mu_1 - \mu_0} of the
#' restricted mean survival times \eqn{\mu_j = \int_0^\tau S_j(t) dt} (eq. 1); the restricted standard deviation of
#' \eqn{\min(T, \tau)} is \eqn{\{2\int_0^\tau t S_j(t) dt - \mu_j^2\}^{1/2}} (eq. 2), both in closed form for the
#' piecewise-constant hazards of \code{survival} (Appendix of the paper). The number of subjects is that of a comparison of two
#' means, \eqn{n = (1 + r)(z_{1-\alpha/s} + z_{1-\beta})^2 (\sigma_0^2 + \sigma_1^2 / r) / \Delta^2} with \eqn{r} =
#' \code{ratio} (eq. 3), where \eqn{\sigma_j} is the restricted standard deviation multiplied by a factor \eqn{\phi_j \ge 1}
#' for the censoring before \eqn{\tau} (eq. 4-5). \eqn{\phi_j} is estimated by Monte Carlo as in the paper: \code{phi_reps}
#' samples of \code{phi_size} subjects of each group are drawn with the design's entry, follow-up and loss, the restricted mean
#' and its standard error are estimated by \code{rmst_estimator}, and \eqn{\phi_j^2 = m\,SE^2 / RSDST_j^2}; \code{n_total} is
#' the mean over the draws and \code{n_se} its Monte Carlo standard error. Every horizon of \code{tau = "optimal"} is evaluated
#' on the same draws (the paper smooths the curve of \eqn{n} against \eqn{\tau} instead); slot \code{details} keeps the
#' grid. \code{events} is the expected number of events (both groups) by the analysis.
#'
#' @section Interpreting the result:
#' \code{events} is the number of events of the compared cause that the analysis needs; it is what determines the power of
#' the log-rank and Cox tests, so a trial is usually run until this number of events is reached. \code{n_total} is the number
#' of subjects expected to produce those events under the assumed hazards, entry and follow-up; \code{prob_event} is the
#' assumed proportion of subjects with an event by the analysis. The rounded numbers are the ones to report (each group
#' rounded up). The answer is only as good as the assumed control hazard, hazard ratio and loss: try a range of values
#' (\code{power} and \code{n} accept several values; \code{plot()} draws the first row). How to read the figures: the curve is
#' the power (or the size needed) computed for the same design with one quantity changed, the filled point is the design as
#' planned, the dotted horizontal line is its power and the dotted vertical line (hazard ratio axis, logarithmic) is no effect;
#' the power rises steeply at first and then flattens, so beyond the flat part more subjects buy little; the size needed grows
#' quickly as the hazard ratio approaches 1 or the power approaches 1. With
#' \code{method = "simulation"} the power is an estimate: \code{power_se} is its Monte Carlo standard error (about 0.013 at
#' power 0.8 with 1000 trials; increase \code{nsim} to make it smaller), \code{events} is the mean number of events per trial
#' and \code{events_q1}, \code{events_median}, \code{events_q3} show their spread; a simulated power clearly below
#' \code{closed_form} means that the approximation of the closed form is optimistic for this design. With \code{type = "rmst"}
#' the trial is planned on \code{n_total} subjects (not on a number of events) and analysed at \code{tau}: \code{rmst_control},
#' \code{rmst_experimental} and \code{rmst_difference} are the expected restricted means (for example the expected years lived
#' in the first \code{tau} years), \code{phi_control} and \code{phi_experimental} show how much censoring before \code{tau}
#' inflates their variance (close to 1 when every subject is followed beyond \code{tau}), and \code{n_se} (or
#' \code{power_se}) the Monte Carlo error of the factors.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Proportional hazards}{the Schoenfeld and Freedman formulas assume a constant hazard ratio; for an effect that
#'     starts late or fades, use \code{method = "lakatos"} or \code{"simulation"} with \code{hr_times}.}
#'   \item{Simulated data}{\code{method = "simulation"} assumes piecewise-constant hazards in the time since entry, uniform
#'     entry, a normal covariate for \code{sd_x}, and a normal adjusting covariate without effect for \code{r2} and \code{rho};
#'     the result describes the planned test only when the trial is analysed with that test.}
#'   \item{Assumed hazards}{the control hazard (\code{survival}), the competing hazard and the loss rate come from earlier
#'     studies; a lower event rate than assumed raises the number of subjects needed for the same number of events.}
#'   \item{Covariate of \code{sd_x}}{proportional hazards in the full model; the formula assumes nothing about the
#'     distribution of the covariate or of the survival times (Hsieh and Lavori 2000), and is accurate for small effects per
#'     standard deviation. \code{r2} is taken from earlier data (the \eqn{R^2} of the regression of the covariate on the others).}
#'   \item{Uniform entry}{subjects enter uniformly over \code{accrual}; otherwise give \code{prob_event} directly.}
#'   \item{Restricted means (\code{type = "rmst"})}{the normal approximation of the difference of the estimated restricted means
#'     (Royston and Parmar 2013, eq. 3, 7); the analysis uses the planned \code{rmst_estimator} and the planned \code{tau}, which
#'     must not exceed the follow-up of the trial; no assumption of proportional hazards is made.}
#'   \item{Competing risks}{with \code{type = "cause_specific"} the competing hazard is the same in both groups; with
#'     \code{"subdistribution"} the experimental incidence is \eqn{1 - (1 - F_0)^{\Delta}}.}
#' }
#' @section Messages and common problems:
#' \itemize{
#'   \item With \code{design}: "'design' must be the result of gs_design()"; "'design' is a group-sequential design of the
#'     log-rank statistic with proportional hazards; ... cannot be combined with it"; "'sides' differs from that of 'design'".
#'     "unknown or unnamed arguments" and "with 'design', 'hr' (or 'n', 'events') must be one number" (\code{power_surv()}).
#'     "'design' is an equivalence design ...": an equivalence design (\code{gs_design(equivalence = )}) is not accepted; change it in \code{gs_design()}.
#'   \item "'power' must be larger than the type I error in the direction of the effect (alpha / sides)": such a power is reached without any effect.
#'   \item "no event of the compared cause can occur by the analysis": the hazards, \code{accrual} and \code{followup} give a probability of 0.
#'   \item "'hr' must differ from 1": there is no difference to detect.
#'   \item "a hazard ratio that changes with time ... needs method = "lakatos" or "simulation""; "'noncompliance', 'dropin'
#'     and 'strata' need method = "lakatos" or "simulation""; "type = ... is computed by method = "schoenfeld" only (...) or by
#'     method = "simulation"".
#'   \item \code{method = "simulation"}: "test = ... does not apply to type = ..."; "test = ... cannot adjust for the
#'     correlated covariate of 'r2'"; "test = "fg_wald" has no strata"; "'noncompliance' and 'dropin' ... are not available with
#'     type = "subdistribution"" (or "with 'sd_x'"); "method = "simulation" generates the trials from 'survival' (or 'strata')
#'     and 'followup'"; "'events' cannot be given with method = "simulation""; "'nsim' must be a whole number between 10 and
#'     1e7"; "rng = "core" needs a whole number as seed"; "'test' is used with method = "simulation" only"; "no number of
#'     subjects up to 2^24 reaches the requested power in the simulation".
#'   \item "method = "freedman" is defined for equal groups (ratio = 1) only".
#'   \item "'sd_x' (a covariate that is not two groups) is available for type = "cox" ... only"; "'r2' ... is available for
#'     type = "cox" ... only; for type = "subdistribution" use 'rho'"; "'ratio' has no meaning with 'sd_x'"; "with 'sd_x',
#'     'prob_event' is one probability".
#'   \item "'loss' is not available for type = "subdistribution"": give the probability of an event in \code{prob_event}.
#'   \item \code{type = "rmst"}: "type = "rmst" needs 'tau' ..."; "'tau' must not exceed accrual + followup"; "'tau' must be
#'     positive numbers or "optimal""; "type = "rmst" is computed by method = "royston_parmar" (Royston & Parmar 2013) or by
#'     method = "simulation""; "'competing' (or 'strata', 'sd_x', 'r2', 'rho', 'prob_event', 'noncompliance', 'dropin') is not
#'     available with type = "rmst": ..."; "type = "rmst" needs the survival of the control group in 'survival' and
#'     'followup'"; "'events' cannot be given with type = "rmst" ..."; "the two groups have the same restricted mean survival
#'     time at tau"; "'phi_size' (or 'phi_reps') must be a whole number between ..."; "every Monte Carlo draw of the variance
#'     inflation failed ...". Elsewhere: "method = "royston_parmar" is the method of type = "rmst" ..."; "'tau' is used with
#'     type = "rmst" only".
#'   \item "give exactly one of 'n' and 'events'" (\code{power_surv()}); "'events' cannot be given with method = "lakatos"".
#'   \item Arguments outside their range ("'alpha' must be between 0 and 1", "'sides' must be 1 or 2", "'rho' must be between
#'     -1 and 1 (exclusive)", "'r2' must be >= 0 and < 1") are refused with the name of the argument.
#' }
#' @section Works with:
#' \code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{autoplot} and \code{sx_references(x)}. With
#' \code{design = } the result is a \code{SurvXGSDesign}, whose methods are those of \code{\link{gs_design}}. The planned
#' analysis is run with \code{\link{logrank_test}}, \code{\link{cox}}, \code{\link{csc}} or \code{\link{fg}}, and for
#' \code{type = "rmst"} with \code{\link{parsurv}(baseline = "rp", df = 3)} and \code{predict(type = "rmst")} in each group,
#' or with \code{\link{rmst}}. It is a design
#' calculation, not a fitted model: \code{predict}, \code{coef} and the evaluators refuse it with a message.
#' @section Validation:
#' Schoenfeld sample sizes agree with \code{rpact::getSampleSizeSurvival} to \eqn{3 \times 10^{-12}} on 96 designs and with
#' \code{gsDesign::nSurv} and \code{gsDesign::nEvents} to rounding error; Freedman sample sizes with \code{gsDesign::nSurv}
#' and \code{powerSurvEpi::ssizeCT.default}. Powers differ from \code{rpact::getPowerSurvival} by up to \eqn{1.4 \times
#' 10^{-4}} because \code{rpact} adds the probability of rejecting in the wrong direction; without that term they agree to
#' \eqn{10^{-16}}. The Lakatos model reproduces the example of the paper (102 deaths, 139 subjects); the cause-specific and
#' subdistribution formulas agree with independent code to \eqn{5 \times 10^{-13}}. With \code{sd_x} and \code{r2} the numbers
#' of subjects equal those of \code{powerSurvEpi::ssizeEpiCont} in 96 of 96 designs and the powers those of
#' \code{powerEpiCont} to \eqn{4 \times 10^{-16}}; the example of Hsieh and Lavori (2000) is reproduced up to the rounding of
#' the paper; in a Monte Carlo with \code{\link{cox}} the simulated power was 0.76 to 0.80 for a designed 0.80, the shortfall
#' growing with the effect per standard deviation as the formula is a small-effect approximation. With
#' \code{method = "simulation"} (2000 trials per design) the simulated powers agree with the closed forms and the Lakatos model
#' and with an independent simulation analysed with \pkg{survival} and \pkg{cmprsk} within Monte Carlo error (largest |z| 1.84 in
#' 15 comparisons), the mean events equal n times the exact probability of an event, and the type I error of every test at
#' hazard ratio 1 is 0.047 to 0.054 (20000 trials). With \code{type = "rmst"} the closed forms of the restricted mean and
#' standard deviation agree with numerical integrals to \eqn{2 \times 10^{-14}}; Table 1 of Royston and Parmar (2013) is
#' reproduced (14 designs: numbers of subjects within 4, horizons within 0.3 years); the Royston-Parmar estimator of each group
#' equals \code{rstpm2::stpm2(df = 3)} (estimates \eqn{2 \times 10^{-8}}, standard errors \eqn{10^{-6}}) and the Kaplan-Meier
#' test equals \code{survRM2::rmst2}; \eqn{\phi} agrees with an independent implementation within Monte Carlo error (14 to 19
#' times faster); the simulated power at the designed size is 88.7 to 91.0 percent for 90, and the type I error 0.049 to 0.054
#' (10000 trials), as for independent code.
#'
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXPower}. Slot \code{result} is a data frame with one row per value of \code{power}
#'   or \code{n}: \code{power}, \code{events}, \code{n_total}, \code{n_control}, \code{n_experimental} (not rounded), the
#'   probabilities of an event \code{prob_control}, \code{prob_experimental}, \code{prob_event} (averaged over the groups), and
#'   for \code{method = "simulation"} also \code{power_se}, \code{events_q1}, \code{events_median}, \code{events_q3},
#'   \code{failed} (trials whose analysis failed) and \code{closed_form} (the power, or for \code{sample_size_surv()} the total
#'   number of subjects, of the closed form for the same design; \code{NA} when none applies), \code{events} being the mean per
#'   trial and \code{prob_control}, \code{prob_experimental} \code{NA}; the settings keep \code{test}, \code{nsim} and the seed
#'   used. With \code{type = "rmst"} also \code{power_se} (\code{power_surv()}) and \code{n_se} (\code{sample_size_surv()}),
#'   Monte Carlo standard errors from the draws of \eqn{\phi}, and \code{tau}, \code{rmst_control}, \code{rmst_experimental},
#'   \code{rmst_difference}, \code{rsdst_control}, \code{rsdst_experimental}, \code{phi_control}, \code{phi_experimental},
#'   \code{failed} (draws whose estimate failed); with \code{method = "simulation"} also \code{tau}; with \code{tau = "optimal"}
#'   slot \code{details} holds the grid (\code{tau}, \code{rmst_difference}, the factors, \code{n_total}, \code{n_se},
#'   \code{power}, \code{power_se}). For \code{sample_size_surv()} the numbers rounded up (\code{events_rounded}, \code{n_control_rounded},
#'   \code{n_experimental_rounded}, \code{n_total_rounded}, each group rounded up separately). With \code{sd_x} there are
#'   no groups: \code{n_control}, \code{n_experimental} and their rounded values are \code{NA}, and \code{n_total_rounded} is
#'   \code{n_total} rounded up. For \code{method = "lakatos"},
#'   slot \code{details} holds the state probabilities of the model at the end of every interval. \code{print()},
#'   \code{summary()}, \code{as.data.frame()}, \code{plot()} (\code{what = "n"}: power against the total number of subjects;
#'   \code{what = "hr"}: power against the hazard ratio; \code{what = "size_hr"} and \code{what = "size_power"}: the number of
#'   subjects (or events) needed against the hazard ratio and against the power, for the closed-form methods; \code{title},
#'   \code{subtitle}, \code{xlab} and \code{ylab} replace the texts of the figure and \code{NULL} removes one; \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer) and \code{autoplot()} (with \pkg{ggplot2}) apply.
#' @references Schoenfeld DA (1983). Biometrics 39:499-503. Freedman LS (1982). Statistics in Medicine 1:121-129. Lakatos E
#'   (1988). Biometrics 44:229-241. Pintilie M (2002). Statistics in Medicine 21:3317-3324. Latouche A, Porcher R, Chevret S
#'   (2004). Statistics in Medicine 23:3263-3274. Hsieh FY, Lavori PW (2000). Controlled Clinical Trials 21:552-560.
#'   Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009). Statistics in Medicine 28:956-971. Beyersmann J, Allignol A,
#'   Schumacher M (2012). Competing Risks and Multistate Models with R. Springer. Fine JP, Gray RJ (1999). Journal of the
#'   American Statistical Association 94:496-509. Royston P, Parmar MKB (2013). BMC Medical Research Methodology 13:152.
#'   Royston P, Parmar MKB (2002). Statistics in Medicine 21:2175-2197.
#'   All references: \code{sx_references("sample_size_surv")}.
#' @seealso \code{\link{logrank_test}}, \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{rmst}},
#'   \code{\link{parsurv}}
#' @examples
#' # events and subjects for a hazard ratio of 0.7, 2 years of entry and 3 more years of follow-up,
#' # median survival of 4 years in the control group
#' sample_size_surv(power = 0.8, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
#' power_surv(n = c(400, 600), hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
#' # the example of Lakatos (1988): loss, noncompliance and drop-in
#' sample_size_surv(power = 0.9, hr = log(1 - 0.3935) / log(1 - 0.6321), method = "lakatos",
#'                  followup = 2, survival = -log(1 - 0.6321), loss = -log(1 - 0.03),
#'                  noncompliance = -log(1 - 0.04), dropin = -log(1 - 0.05), intervals = 20)
#' # subdistribution hazard ratio 0.6 with a competing cause
#' sample_size_surv(power = 0.8, hr = 0.6, type = "subdistribution", followup = 5,
#'                  survival = 0.1, competing = 0.05)
#' # a continuous covariate (Hsieh and Lavori 2000, example): standard deviation 0.3126, log
#' # hazard ratio 1 per unit, one-sided alpha 0.05, power 0.8, death rate 0.738, R-squared
#' # 0.1837 with the other covariates
#' sample_size_surv(power = 0.8, hr = exp(1), type = "cox", sd_x = 0.3126, sides = 1,
#'                  prob_event = 0.738, r2 = 0.1837)
#' # the power of the first design by simulation of 500 trials analysed with the Wald test
#' # of the Cox model
#' power_surv(n = 562, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4),
#'            method = "simulation", test = "cox_wald", nsim = 500, seed = 1)
#' # restricted mean survival time at 7.5 years, 5 years of entry and 3 more years of
#' # follow-up: the proportional-hazards design of Royston and Parmar (2013), GOG111
#' # control hazards
#' gog <- list(rate = c(0.264, 0.385, 0.425, 0.372, 0.320, 0.280, 0.261, 0.245), cut = 0:7)
#' sample_size_surv(power = 0.9, hr = 0.71, type = "rmst", survival = gog, accrual = 5,
#'                  followup = 3, tau = 7.5, seed = 2013)
#' @export
sample_size_surv <- function(power = 0.8, hr, type = c("logrank", "cox", "cause_specific", "subdistribution", "rmst"),
                             method = c("schoenfeld", "freedman", "lakatos", "simulation", "royston_parmar"), alpha = 0.05, sides = 2L,
                             ratio = 1, accrual = 0, followup = NULL, survival = NULL, competing = NULL, prob_event = NULL, loss = 0,
                             noncompliance = 0, dropin = 0, hr_times = NULL, strata = NULL, rho = 0, sd_x = NULL, r2 = 0,
                             integration = c("exact", "simpson"), intervals = 100L, test = NULL, nsim = 1000L, seed = NULL,
                             rng = c("R", "core"), tau = NULL, rmst_estimator = c("rp", "km"), phi_size = 10000L, phi_reps = 50L,
                             design = NULL) {
  .sx_check_args()
  if (missing(hr)) stop("'hr' is required: the hazard ratio of the experimental to the control group", call. = FALSE)
  cl <- match.call()
  if (!is.null(design)) {
    .gs_guard(match.call(expand.dots = FALSE), "sample_size_surv")
    .pw_check_vec(power, "power", open01 = TRUE)
    if (length(power) != 1L) stop("with 'design', 'power' must be one number", call. = FALSE)
    sup <- list(alpha = !missing(alpha), sides = !missing(sides), ratio = !missing(ratio), survival = !is.null(survival),
                accrual = !missing(accrual), followup = !is.null(followup), loss = !missing(loss), integration = !missing(integration))
    return(.gs_sample_size(cl, design, hr, power, alpha, sides, ratio, accrual, followup, survival, loss, match.arg(integration), sup))
  }
  type <- match.arg(type)
  method <- if (missing(method) && type == "rmst") "royston_parmar" else match.arg(method)
  s <- .pw_settings(hr = hr, type = type, method = method, alpha = alpha, sides = sides, ratio = ratio,
                    accrual = accrual, followup = followup, survival = survival, competing = competing, prob_event = prob_event,
                    loss = loss, noncompliance = noncompliance, dropin = dropin, hr_times = hr_times, strata = strata, rho = rho,
                    sd_x = sd_x, r2 = r2, integration = match.arg(integration), intervals = intervals, test = test, nsim = nsim,
                    seed = seed, rng = match.arg(rng), tau = tau, rmst_estimator = match.arg(rmst_estimator), phi_size = phi_size,
                    phi_reps = phi_reps)
  .pw_check_vec(power, "power", open01 = TRUE)
  .pw_check_power(power, s$alpha, s$sides)
  rows <- lapply(power, function(p) .pw_eval(s, power = p))
  .pw_object(cl, "sample_size", s, rows)
}

#' @rdname sample_size_surv
#' @export
power_surv <- function(n = NULL, events = NULL, hr, ...) {
  .sx_check_args()
  if (missing(hr)) stop("'hr' is required: the hazard ratio of the experimental to the control group", call. = FALSE)
  cl <- match.call()
  args <- list(...)
  if (!is.null(args$design)) {
    .gs_guard(as.call(c(list(as.name("power_surv")), args)), "power_surv")
    if (is.null(n) == is.null(events)) stop("give exactly one of 'n' and 'events'", call. = FALSE)
    nm <- names(args)
    bad <- setdiff(nm, names(formals(sample_size_surv)))
    if (length(bad) || is.null(nm) || any(nm == ""))
      stop("power_surv(): unknown or unnamed arguments", if (length(bad)) paste0(": ", paste(bad, collapse = ", ")), call. = FALSE)
    for (a in c("hr", "n", "events")) {
      v <- get(a)
      if (is.null(v)) next
      .pw_check_vec(v, a)
      if (length(v) != 1L) stop("with 'design', '", a, "' must be one number", call. = FALSE)
    }
    sup <- list(ratio = "ratio" %in% nm, survival = "survival" %in% nm, accrual = "accrual" %in% nm, followup = "followup" %in% nm,
                loss = "loss" %in% nm, integration = "integration" %in% nm)
    if (!is.null(args$alpha) || !is.null(args$sides)) stop("'alpha' and 'sides' are those of 'design'; make a design with the values you need", call. = FALSE)
    return(.gs_power(cl, args$design, hr, n, events, sup, args$alpha, args$ratio, args$accrual, args$followup, args$survival, args$loss,
                     if (is.null(args$integration)) "exact" else match.arg(args$integration, c("exact", "simpson"))))
  }
  bad <- setdiff(names(args), setdiff(names(formals(sample_size_surv)), c("power", "hr")))
  if (length(bad) || (length(args) && is.null(names(args))) || any(names(args) == ""))
    stop("power_surv(): unknown or unnamed arguments", if (length(bad)) paste0(": ", paste(bad, collapse = ", ")), call. = FALSE)
  if (is.null(n) == is.null(events)) stop("give exactly one of 'n' and 'events'", call. = FALSE)
  f <- formals(sample_size_surv)
  get_arg <- function(a) if (a %in% names(args)) args[[a]] else eval(f[[a]])
  type <- match.arg(get_arg("type"), eval(f$type))
  method <- if (!("method" %in% names(args)) && type == "rmst") "royston_parmar" else match.arg(get_arg("method"), eval(f$method))
  s <- .pw_settings(hr = hr, type = type, method = method, alpha = get_arg("alpha"), sides = get_arg("sides"), ratio = get_arg("ratio"),
                    accrual = get_arg("accrual"), followup = get_arg("followup"), survival = get_arg("survival"),
                    competing = get_arg("competing"), prob_event = get_arg("prob_event"), loss = get_arg("loss"),
                    noncompliance = get_arg("noncompliance"), dropin = get_arg("dropin"), hr_times = get_arg("hr_times"),
                    strata = get_arg("strata"), rho = get_arg("rho"), sd_x = get_arg("sd_x"), r2 = get_arg("r2"),
                    integration = match.arg(get_arg("integration"), eval(f$integration)), intervals = get_arg("intervals"),
                    test = get_arg("test"), nsim = get_arg("nsim"), seed = get_arg("seed"), rng = match.arg(get_arg("rng"), eval(f$rng)),
                    tau = get_arg("tau"), rmst_estimator = match.arg(get_arg("rmst_estimator"), eval(f$rmst_estimator)),
                    phi_size = get_arg("phi_size"), phi_reps = get_arg("phi_reps"))
  if (!is.null(n)) {
    .pw_check_vec(n, "n")
    rows <- lapply(n, function(v) .pw_eval(s, n = v))
  } else {
    if (s$type == "rmst")
      stop("'events' cannot be given with type = \"rmst\": the power of a comparison of restricted means depends on the number of subjects; give 'n'",
           call. = FALSE)
    if (s$method %in% c("lakatos", "simulation"))
      stop("'events' cannot be given with method = \"", s$method, "\", ", if (s$method == "lakatos") "whose model gives the events from 'n'" else
           "which simulates trials of a given number of subjects", "; give 'n'", call. = FALSE)
    .pw_check_vec(events, "events")
    rows <- lapply(events, function(v) .pw_eval(s, events = v))
  }
  .pw_object(cl, "power", s, rows)
}

# ---- argument checks and the hazard specifications -------------------------------------------------------------------------
.pw_check_vec <- function(x, what, open01 = FALSE) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)))
    stop("'", what, "' must be finite numbers", call. = FALSE)
  if (open01 && any(x <= 0 | x >= 1)) stop("'", what, "' must be between 0 and 1 (exclusive)", call. = FALSE)
  if (!open01 && any(x <= 0)) stop("'", what, "' must be positive", call. = FALSE)
  invisible(TRUE)
}

# a power at or below the one-sided type I error is reached without any effect: no size belongs to it
.pw_check_power <- function(power, alpha, sides) {
  if (any(.sx_cmp("le", power, rep(.sx_ew("div", alpha, as.double(sides)), length(power)))))
    stop("'power' must be larger than the type I error in the direction of the effect (alpha / sides), which is the power without any effect", call. = FALSE)
  invisible(TRUE)
}

.pw_whole <- function(x, what, lo, hi) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != round(x) || x < lo || x > hi)
    stop("'", what, "' must be a whole number between ", format(lo), " and ", format(hi), call. = FALSE)
  as.integer(x)
}

.pw_scalar <- function(x, what, lower = 0, strict = FALSE, upper = Inf) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || (if (strict) x <= lower else x < lower) || x > upper)
    stop("'", what, "' must be a single finite number ", if (strict) "> " else ">= ", lower,
         if (is.finite(upper)) paste0(" and <= ", upper), call. = FALSE)
  as.double(x)
}

# a hazard given as a rate, a piecewise rate, a median or survival points: list(cut, rate) of a piecewise-constant hazard
.pw_hazard <- function(x, what) {
  bad <- function(msg) stop("'", what, "': ", msg, call. = FALSE)
  if (is.numeric(x) && !is.list(x)) {
    if (length(x) != 1L || !is.finite(x) || x < 0) bad("a single number is a constant hazard rate and must be finite and >= 0")
    return(list(cut = 0, rate = as.double(x)))
  }
  if (!is.list(x)) bad("give a hazard rate, or a list with 'rate' (and 'cut'), 'median', or 'time' and 'surv'")
  nm <- names(x)
  if ("median" %in% nm) {
    m <- x$median
    if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m <= 0) bad("'median' must be a single positive number")
    return(list(cut = 0, rate = .sx_ew("div", .sx_ew("log", 2), m)))          # exponential: S(median) = 1/2
  }
  if ("rate" %in% nm) {
    r <- x$rate; ct <- if (is.null(x$cut)) 0 else x$cut
    if (!is.numeric(r) || !length(r) || any(!is.finite(r)) || any(r < 0)) bad("'rate' must be finite numbers >= 0")
    if (!is.numeric(ct) || length(ct) != length(r) || any(!is.finite(ct)) || ct[1L] != 0 || (length(ct) > 1L && any(diff(ct) <= 0)))
      bad("'cut' must start at 0, increase, and have one value per rate")
    return(list(cut = as.double(ct), rate = as.double(r)))
  }
  if (all(c("time", "surv") %in% nm)) {
    tt <- x$time; sv <- x$surv; k <- length(tt)
    if (!is.numeric(tt) || !is.numeric(sv) || !k || length(sv) != k || any(!is.finite(tt)) || any(!is.finite(sv)) || tt[1L] <= 0 ||
        (k > 1L && (any(diff(tt) <= 0) || any(diff(sv) > 0))) || any(sv <= 0) || any(sv >= 1))
      bad("'time' must be positive and increasing, 'surv' strictly between 0 and 1 and not increasing")
    # constant hazard between the points: rate_j = (-log S_j + log S_{j-1}) / (t_j - t_{j-1}), S_0 = 1 at t_0 = 0
    H <- .sx_ew("neglog", sv)
    r <- .sx_ew("div", .sx_ew("sub", H, c(0, H[-k])), .sx_ew("sub", tt, c(0, tt[-k])))
    return(list(cut = c(0, tt[-k]), rate = r))
  }
  bad("give a hazard rate, or a list with 'rate' (and 'cut'), 'median', or 'time' and 'surv'")
}

# two piecewise hazards on the union of their cut points (layout; the values by the core step function)
.pw_merge <- function(a, b) {
  ct <- sort(unique(c(a$cut, b$cut)))
  list(cut = ct, r1 = .step_at(a$cut, a$rate, ct), r2 = .step_at(b$cut, b$rate, ct))
}

.pw_settings <- function(hr, type, method, alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss,
                         noncompliance, dropin, hr_times, strata, rho, integration, intervals, sd_x = NULL, r2 = 0, test = NULL,
                         nsim = 1000L, seed = NULL, rng = "R", tau = NULL, rmst_estimator = "rp", phi_size = 10000L, phi_reps = 50L) {
  force(rmst_estimator)                                                          # checked in every call, also where it has no effect
  intervals <- .pw_whole(intervals, "intervals", 1, 1e6)
  nsim <- .pw_whole(nsim, "nsim", 10, 1e7)
  phi_size <- .pw_whole(phi_size, "phi_size", 10, 1e7); phi_reps <- .pw_whole(phi_reps, "phi_reps", 2, 1e5)
  if (type == "rmst")
    return(.pw_rmst_settings(hr, method, alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss, noncompliance,
                             dropin, hr_times, strata, rho, integration, sd_x, r2, test, nsim, seed, rng, tau, rmst_estimator, phi_size,
                             phi_reps))
  if (method == "royston_parmar")
    stop("method = \"royston_parmar\" is the method of type = \"rmst\" (Royston & Parmar 2013); use type = \"rmst\"", call. = FALSE)
  if (!is.null(tau)) stop("'tau' is used with type = \"rmst\" only", call. = FALSE)
  sim <- method == "simulation"
  lak <- method == "lakatos" || sim                                             # the features of the Lakatos model are simulated too
  if (!is.numeric(hr) || !length(hr) || any(!is.finite(hr)) || any(hr <= 0)) stop("'hr' must be positive finite numbers", call. = FALSE)
  if (length(hr) > 1L || !is.null(hr_times)) {
    if (!lak) stop("a hazard ratio that changes with time ('hr' with several values, 'hr_times') needs method = \"lakatos\" or \"simulation\"; the closed forms assume proportional hazards", call. = FALSE)
    if (!is.numeric(hr_times) || length(hr_times) != length(hr) || any(!is.finite(hr_times)) || hr_times[1L] != 0 ||
        (length(hr_times) > 1L && any(diff(hr_times) <= 0)))
      stop("'hr_times' must start at 0, increase, and have one value per value of 'hr'", call. = FALSE)
  } else if (hr == 1) stop("'hr' must differ from 1", call. = FALSE)
  if (type != "logrank" && !(method %in% c("schoenfeld", "simulation")))
    stop("type = \"", type, "\" is computed by method = \"schoenfeld\" only (", switch(type, cox = "Schoenfeld 1983",
         cause_specific = "Pintilie 2002", subdistribution = "Latouche et al. 2004"), ") or by method = \"simulation\"", call. = FALSE)
  alpha <- .pw_scalar(alpha, "alpha", 0, TRUE, 1); if (alpha >= 1) stop("'alpha' must be between 0 and 1", call. = FALSE)
  if (!(identical(as.numeric(sides), 1) || identical(as.numeric(sides), 2))) stop("'sides' must be 1 or 2", call. = FALSE)
  ratio <- .pw_scalar(ratio, "ratio", 0, TRUE)
  q <- if (lak) .sx_ew("div", ratio, .sx_ew("add", ratio, 1))  # proportion in the experimental group (the closed
                                                                              # forms compute it in sc_power_size)
  rho <- .pw_scalar(rho, "rho", -1, upper = 1)
  if (rho <= -1 || rho >= 1) stop("'rho' must be between -1 and 1 (exclusive)", call. = FALSE)
  if (rho != 0 && type != "subdistribution")
    stop("'rho' (correlation with another covariate) is available for type = \"subdistribution\" (Latouche et al. 2004, eq. 5) only", call. = FALSE)
  r2 <- .pw_scalar(r2, "r2", 0, upper = 1)
  if (r2 >= 1) stop("'r2' must be >= 0 and < 1", call. = FALSE)
  if (r2 != 0 && type != "cox")
    stop("'r2' (squared multiple correlation with the other covariates) is available for type = \"cox\" (Hsieh & Lavori 2000) only; for type = \"subdistribution\" use 'rho'", call. = FALSE)
  if (!is.null(sd_x)) {
    if (type != "cox") stop("'sd_x' (a covariate that is not two groups) is available for type = \"cox\" (Hsieh & Lavori 2000) only", call. = FALSE)
    sd_x <- .pw_scalar(sd_x, "sd_x", 0, TRUE)
    if (ratio != 1) stop("'ratio' has no meaning with 'sd_x' (one covariate, no groups); leave it at 1", call. = FALSE)
    if (!is.null(prob_event) && length(prob_event) != 1L)
      stop("with 'sd_x', 'prob_event' is one probability: that of an event in the whole sample (Hsieh & Lavori 2000)", call. = FALSE)
    if (!is.null(competing)) stop("'competing' is used with type = \"cause_specific\" or \"subdistribution\" only", call. = FALSE)
  }
  if (method == "freedman" && ratio != 1) stop("method = \"freedman\" is defined for equal groups (ratio = 1) only; use method = \"schoenfeld\"", call. = FALSE)
  accrual <- .pw_scalar(accrual, "accrual")
  loss <- .pw_scalar(loss, "loss"); noncompliance <- .pw_scalar(noncompliance, "noncompliance"); dropin <- .pw_scalar(dropin, "dropin")
  if (!lak && (noncompliance > 0 || dropin > 0 || !is.null(strata)))
    stop("'noncompliance', 'dropin' and 'strata' need method = \"lakatos\" or \"simulation\"", call. = FALSE)
  if (sim && (noncompliance > 0 || dropin > 0) && (type == "subdistribution" || !is.null(sd_x)))
    stop("'noncompliance' and 'dropin' move a subject between the hazards of the two groups (Lakatos 1988); they are not available ",
         if (!is.null(sd_x)) "with 'sd_x' (no groups)" else "with type = \"subdistribution\"", call. = FALSE)
  if (!sim && type == "subdistribution" && loss > 0)
    stop("'loss' is not available for type = \"subdistribution\": give the probability of an event in 'prob_event' (Latouche et al. 2004 use the proportion of events of the cause)", call. = FALSE)
  cr <- type %in% c("cause_specific", "subdistribution")
  if (!cr && !is.null(competing)) stop("'competing' is used with type = \"cause_specific\" or \"subdistribution\" only", call. = FALSE)
  s <- list(hr = as.double(hr), hr_times = if (!is.null(hr_times)) as.double(hr_times), type = type, method = method, alpha = alpha,
            sides = as.integer(sides), ratio = ratio, q = q, accrual = accrual, loss = loss, noncompliance = noncompliance,
            dropin = dropin, rho = rho, r2 = r2, sd_x = sd_x, integration = integration, prob_event = NULL, followup = NULL, survival = NULL,
            competing = NULL, strata = NULL, intervals = NULL, test = NULL, nsim = NULL, seed = NULL, rng = rng)
  if (sim) {
    s[c("test", "nsim", "seed")] <- .pw_sim_settings(type, test, nsim, seed, rng, sd_x, r2, rho, strata)
  } else if (!is.null(test)) stop("'test' is used with method = \"simulation\" only (the closed forms give the test they are derived for)", call. = FALSE)
  if (!is.null(prob_event)) {
    if (lak) stop("method = \"", method, "\" computes the probability of an event from 'survival'; 'prob_event' cannot be given", call. = FALSE)
    if (!is.null(survival)) stop("give 'survival' or 'prob_event', not both", call. = FALSE)
    if (!is.numeric(prob_event) || !(length(prob_event) %in% 1:2) || any(!is.finite(prob_event)) || any(prob_event <= 0 | prob_event > 1))
      stop("'prob_event' must be one or two probabilities in (0, 1]", call. = FALSE)
    s$prob_event <- rep_len(as.double(prob_event), 2L)
    return(s)
  }
  if (sim && is.null(survival) && is.null(strata))
    stop("method = \"simulation\" generates the trials from 'survival' (or 'strata') and 'followup'", call. = FALSE)
  if (is.null(survival) && is.null(strata)) return(s)                       # only events or power from events can be computed
  s$followup <- .pw_scalar(if (is.null(followup)) stop("'followup' is needed with 'survival'", call. = FALSE) else followup, "followup")
  if (accrual + s$followup <= 0) stop("'accrual' + 'followup' must be positive", call. = FALSE)
  if (lak) {
    s$intervals <- intervals
    if (!is.null(strata)) {
      if (!is.null(survival)) stop("with 'strata', give the hazards in strata$survival, not in 'survival'", call. = FALSE)
      if (!is.null(sd_x)) stop("'strata' with 'sd_x' is not available: give the hazard of the whole sample in 'survival'", call. = FALSE)
      if (!is.list(strata) || !is.numeric(strata$share) || !is.list(strata$survival) || length(strata$share) != length(strata$survival) ||
          length(strata$share) < 1L || any(!is.finite(strata$share)) || any(strata$share <= 0))
        stop("'strata' must be a list with 'share' (positive numbers) and 'survival' (one hazard per stratum)", call. = FALSE)
      if (.sx_ew("absdiff", .sx_reduce("sum", strata$share), 1) > 1e-9) stop("strata$share must sum to 1", call. = FALSE)
      s$strata <- list(share = as.double(strata$share),
                       survival = lapply(seq_along(strata$survival), function(i) .pw_hazard(strata$survival[[i]], paste0("strata$survival[[", i, "]]"))))
      if (cr) {
        if (is.null(competing)) stop("type = \"", type, "\" needs the hazard of the competing cause in 'competing'", call. = FALSE)
        s$competing <- .pw_hazard(competing, "competing")                        # the same in every stratum
      }
      return(s)
    }
  }
  s$survival <- .pw_hazard(survival, "survival")
  if (cr) {
    if (is.null(competing)) stop("type = \"", type, "\" needs the hazard of the competing cause in 'competing' (or 'prob_event')", call. = FALSE)
    s$competing <- .pw_hazard(competing, "competing")
  }
  s
}

# the test, number of trials and seed of method = "simulation" (docs/R8B_POWER_DESIGN.md section 8)
.pw_tests <- c("logrank", "cox_score", "cox_wald", "gray", "fg_wald", "rmst")
.pw_sim_settings <- function(type, test, nsim, seed, rng, sd_x, r2, rho, strata) {
  if (is.null(test)) test <- switch(type, logrank = "logrank", cox = "cox_wald", cause_specific = "logrank", subdistribution = "fg_wald",
                                    rmst = "rmst")
  if (!is.character(test) || length(test) != 1L || !(test %in% .pw_tests))
    stop("'test' must be one of ", paste0("\"", .pw_tests, "\"", collapse = ", "), call. = FALSE)
  ok <- if (type == "rmst") "rmst" else if (type == "subdistribution") c("gray", "fg_wald") else if (!is.null(sd_x)) c("cox_score", "cox_wald") else
    c("logrank", "cox_score", "cox_wald")
  if (!(test %in% ok))
    stop("test = \"", test, "\" does not apply to type = \"", type, "\"", if (!is.null(sd_x)) " with 'sd_x'", "; use ",
         paste0("\"", ok, "\"", collapse = " or "), call. = FALSE)
  if ((r2 != 0 || rho != 0) && test %in% c("logrank", "gray"))
    stop("test = \"", test, "\" cannot adjust for the correlated covariate of '", if (r2 != 0) "r2" else "rho", "'; use ",
         if (type == "subdistribution") "test = \"fg_wald\"" else "test = \"cox_wald\" or \"cox_score\"", call. = FALSE)
  if (test == "fg_wald" && !is.null(strata))
    stop("test = \"fg_wald\" has no strata; use test = \"gray\" (stratified) or give no strata", call. = FALSE)
  list(test, nsim, .resolve_seed(seed, rng))
}

# settings of type = "rmst" (Royston & Parmar 2013; docs/R8B_POWER_DESIGN.md section 9)
.pw_rmst_settings <- function(hr, method, alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss, noncompliance,
                              dropin, hr_times, strata, rho, integration, sd_x, r2, test, nsim, seed, rng, tau, rmst_estimator, phi_size,
                              phi_reps) {
  if (!(method %in% c("royston_parmar", "simulation")))
    stop("type = \"rmst\" is computed by method = \"royston_parmar\" (Royston & Parmar 2013) or by method = \"simulation\"", call. = FALSE)
  if (!is.numeric(hr) || !length(hr) || any(!is.finite(hr)) || any(hr <= 0)) stop("'hr' must be positive finite numbers", call. = FALSE)
  if (length(hr) > 1L || !is.null(hr_times)) {
    if (!is.numeric(hr_times) || length(hr_times) != length(hr) || any(!is.finite(hr_times)) || hr_times[1L] != 0 ||
        (length(hr_times) > 1L && any(diff(hr_times) <= 0)))
      stop("'hr_times' must start at 0, increase, and have one value per value of 'hr'", call. = FALSE)
  } else if (hr == 1) stop("'hr' must differ from 1", call. = FALSE)
  no <- function(what, why = "the design of Royston & Parmar (2013) compares two groups from their survival curves")
    stop("'", what, "' is not available with type = \"rmst\": ", why, call. = FALSE)
  if (!is.null(competing)) no("competing", "no sample-size formula for the restricted mean time lost under competing risks is available")
  if (!is.null(strata)) no("strata")
  if (!is.null(sd_x)) no("sd_x", "a restricted mean is compared between two groups, not along a covariate")
  if (!identical(as.numeric(r2), 0)) no("r2")
  if (!identical(as.numeric(rho), 0)) no("rho")
  if (!is.null(prob_event)) no("prob_event", "the restricted means are computed from 'survival'")
  if (!identical(as.numeric(noncompliance), 0)) no("noncompliance")
  if (!identical(as.numeric(dropin), 0)) no("dropin")
  if (is.null(survival)) stop("type = \"rmst\" needs the survival of the control group in 'survival' and 'followup'", call. = FALSE)
  alpha <- .pw_scalar(alpha, "alpha", 0, TRUE, 1); if (alpha >= 1) stop("'alpha' must be between 0 and 1", call. = FALSE)
  if (!(identical(as.numeric(sides), 1) || identical(as.numeric(sides), 2))) stop("'sides' must be 1 or 2", call. = FALSE)
  ratio <- .pw_scalar(ratio, "ratio", 0, TRUE)
  accrual <- .pw_scalar(accrual, "accrual"); loss <- .pw_scalar(loss, "loss")
  followup <- .pw_scalar(if (is.null(followup)) stop("'followup' is needed with 'survival'", call. = FALSE) else followup, "followup")
  total <- .sx_ew("add", accrual, followup)
  if (total <= 0) stop("'accrual' + 'followup' must be positive", call. = FALSE)
  if (is.null(tau)) stop("type = \"rmst\" needs 'tau': the horizon of the restricted mean, a number in (0, accrual + followup], or \"optimal\"",
                         call. = FALSE)
  if (is.character(tau)) {
    if (!identical(tau, "optimal")) stop("'tau' must be positive numbers or \"optimal\"", call. = FALSE)
  } else {
    if (!is.numeric(tau) || !length(tau) || any(!is.finite(tau)) || any(tau <= 0)) stop("'tau' must be positive numbers or \"optimal\"", call. = FALSE)
    if (any(tau > total)) stop("'tau' must not exceed accrual + followup (", format(total), "), the longest follow-up of the design", call. = FALSE)
    tau <- as.double(tau)
  }
  s <- list(hr = as.double(hr), hr_times = if (!is.null(hr_times)) as.double(hr_times), type = "rmst", method = method, alpha = alpha,
            sides = as.integer(sides), ratio = ratio, q = .sx_ew("div", ratio, .sx_ew("add", ratio, 1)), accrual = accrual, loss = loss,
            noncompliance = 0, dropin = 0, rho = 0, r2 = 0, sd_x = NULL, integration = integration, prob_event = NULL,
            followup = followup, survival = .pw_hazard(survival, "survival"), competing = NULL, strata = NULL, intervals = NULL,
            test = NULL, nsim = NULL, seed = NULL, rng = rng, tau = tau, rmst_estimator = rmst_estimator,
            phi_size = phi_size, phi_reps = phi_reps)
  if (method == "simulation") s[c("test", "nsim", "seed")] <- .pw_sim_settings("rmst", test, nsim, seed, rng, NULL, 0, 0, NULL)
  else {
    if (!is.null(test)) stop("'test' is used with method = \"simulation\" only (the closed forms give the test they are derived for)", call. = FALSE)
    s$seed <- .resolve_seed(seed, rng)
  }
  s
}

# the horizons evaluated: the given value(s) of tau, or the grid of 51 points from the shortest to the longest follow-up (t_des of
# Royston & Parmar 2013); with several horizons the best one is chosen
.pw_rmst_taus <- function(s) {
  if (is.numeric(s$tau)) return(s$tau)
  hi <- .sx_ew("add", s$accrual, s$followup)
  if (s$accrual == 0) return(hi)
  lo <- if (s$followup > 0) s$followup else .sx_ew("div", hi, 51)
  .sx_seq(lo, hi, 51L)
}

# the design of type = "rmst" on the union of the cut points of 'survival' and of hr_times
.pw_rmst_design <- function(s) {
  ct <- sort(unique(c(s$survival$cut, s$hr_times)))
  h0 <- .step_at(s$survival$cut, s$survival$rate, ct)
  hr <- if (is.null(s$hr_times)) rep(s$hr, length(ct)) else .step_at(s$hr_times, s$hr, ct)
  list(cut = as.double(ct), h0 = as.double(h0), hr = as.double(hr), loss = if (s$loss > 0) rep(s$loss, length(ct)))
}

# sc_power_rmst: one row per horizon (columns of the core) and the index (1-based) of the best horizon
.pw_rmst_core <- function(s, power = NaN, n = NaN, taus = .pw_rmst_taus(s), phi = NULL) {
  d <- .pw_rmst_design(s)
  m <- length(d$cut)
  r <- .with_seed(s$seed, .C("SX_power_rmst", as.integer(m), d$cut, d$h0, d$hr, as.integer(!is.null(d$loss)),
                             if (is.null(d$loss)) double(1) else d$loss, as.double(s$ratio), as.double(s$accrual), as.double(s$followup),
                             as.integer(length(taus)), as.double(taus), as.double(s$alpha), as.integer(s$sides), as.double(power),
                             as.double(n), if (s$rmst_estimator == "km") 1L else 0L, s$phi_size, s$phi_reps, as.integer(!is.null(phi)),
                             if (is.null(phi)) double(1) else as.double(phi), seed = as.double(s$seed),
                             use_r = as.integer(!.seed_core(s$seed)), out = double(15L * length(taus)), best = integer(1), rc = integer(1),
                             NAOK = TRUE, PACKAGE = "SurvX"))
  if (r$rc == -3L) stop("the two groups have the same restricted mean survival time at tau (check 'hr' and 'tau')", call. = FALSE)
  if (r$rc == -4L) stop("every Monte Carlo draw of the variance inflation failed (the spline model needs events in both groups); ",
                        "increase 'phi_size' or use rmst_estimator = \"km\"", call. = FALSE)
  .sx_rc(r$rc, "restricted mean design")
  o <- matrix(r$out, ncol = 15L, byrow = TRUE,
              dimnames = list(NULL, c("tau", "rmst_control", "rmst_experimental", "rmst_difference", "rsdst_control", "rsdst_experimental",
                                      "phi_control", "phi_experimental", "n_total", "n_se", "power", "power_se", "failed", "n_control",
                                      "n_experimental")))
  o[is.nan(o)] <- NA_real_
  list(out = o, best = r$best + 1L)
}

# probabilities of an event by the analysis in the two groups of an RMST design (as .pw_event_probs, hazard ratio per piece)
.pw_rmst_probs <- function(s) {
  d <- .pw_rmst_design(s); k <- length(d$cut)
  integ <- if (s$integration == "exact") 1L else 0L
  c(.pw_prob(k, d$cut, d$h0, 1L, d$loss, s$accrual, s$followup, integ, 1),
    .pw_prob(k, d$cut, .sx_ew("mul", d$h0, d$hr), 1L, d$loss, s$accrual, s$followup, integ, 1))
}

# one row of an RMST design by the method of Royston & Parmar (2013); phi: given factors (curves)
.pw_rmst_eval <- function(s, power = NaN, n = NaN, phi = NULL) {
  R <- .pw_rmst_core(s, power = if (is.nan(n)) power else NaN, n = n, phi = phi)
  o <- R$out[R$best, ]
  pr <- .pw_rmst_probs(s)
  ev <- .sx_ew("add", .sx_ew("mul", o[["n_control"]], pr[1L]), .sx_ew("mul", o[["n_experimental"]], pr[2L]))
  nc <- .sx_ew("ceiling", o[["n_control"]]); ne <- .sx_ew("ceiling", o[["n_experimental"]])
  row <- c(power = o[["power"]], events = ev, n_total = o[["n_total"]], n_control = o[["n_control"]], n_experimental = o[["n_experimental"]],
           prob_control = pr[1L], prob_experimental = pr[2L], prob_event = .sx_ew("div", ev, o[["n_total"]]),
           power_se = o[["power_se"]], n_se = o[["n_se"]], o[c("tau", "rmst_control", "rmst_experimental", "rmst_difference", "rsdst_control",
                                                             "rsdst_experimental", "phi_control", "phi_experimental", "failed")])
  det <- if (nrow(R$out) > 1L) as.data.frame(R$out[, c("tau", "rmst_difference", "phi_control", "phi_experimental", "n_total", "n_se",
                                                      "power", "power_se")])
  list(row = row, rounded = c(.sx_ew("ceiling", ev), nc, ne, .sx_ew("add", nc, ne)), details = det)
}

# the design of method = "simulation" on the union of the cut points of every hazard and of hr_times
.pw_sim_design <- function(s) {
  haz <- if (is.null(s$strata)) list(s$survival) else s$strata$survival
  share <- if (is.null(s$strata)) 1 else s$strata$share
  ct <- sort(unique(c(unlist(lapply(haz, `[[`, "cut")), if (!is.null(s$competing)) s$competing$cut, if (!is.null(s$hr_times)) s$hr_times)))
  m <- length(ct); K <- m * length(haz)
  h1 <- unlist(lapply(haz, function(h) .step_at(h$cut, h$rate, ct)))
  h2 <- if (!is.null(s$competing)) rep(.step_at(s$competing$cut, s$competing$rate, ct), length(haz))
  hr <- if (is.null(s$hr_times)) rep(s$hr, m) else .step_at(s$hr_times, s$hr, ct)
  corr <- if (s$r2 != 0) .sx_ew("sqrt", s$r2) else s$rho
  list(type = switch(s$type, logrank = 0L, cox = 0L, cause_specific = 1L, subdistribution = 2L, rmst = 0L), test = match(s$test, .pw_tests) - 1L,
       m = m, cut = as.double(ct), ns = length(haz), share = as.double(share), h1 = as.double(h1), h2 = h2, hr = as.double(hr),
       loss = if (s$loss > 0) rep(s$loss, K), nc = if (s$noncompliance > 0) rep(s$noncompliance, K),
       di = if (s$dropin > 0) rep(s$dropin, K), corr = as.double(corr))
}

# power for n subjects, or the sample size for a power (search from n0), by simulation; out as sc_power_sim
.pw_sim <- function(s, power = NaN, n = NaN, n0 = NaN, hr = NULL) {
  d <- .pw_sim_design(if (is.null(hr)) s else { s$hr <- hr; s })
  dbl <- function(x) if (is.null(x)) double(1) else as.double(x)
  r <- .with_seed(s$seed, .C("SX_power_sim", d$type, d$test, as.integer(d$m), d$cut, as.integer(d$ns), d$share, d$h1,
                             as.integer(!is.null(d$h2)), dbl(d$h2), d$hr, as.integer(!is.null(d$loss)), dbl(d$loss),
                             as.integer(!is.null(d$nc)), dbl(d$nc), as.integer(!is.null(d$di)), dbl(d$di), as.double(s$q),
                             if (is.null(s$sd_x)) NaN else as.double(s$sd_x), d$corr, as.double(s$accrual), as.double(s$followup),
                             as.double(s$alpha), as.integer(s$sides), as.double(power), as.double(n), as.double(n0), s$nsim,
                             if (is.numeric(s$tau)) as.double(s$tau) else 0, if (identical(s$rmst_estimator, "km")) 1L else 0L,
                             seed = as.double(s$seed), use_r = as.integer(!.seed_core(s$seed)), out = double(11), rc = integer(1),
                             NAOK = TRUE, PACKAGE = "SurvX"))
  if (r$rc == -5L) stop("no number of subjects up to 2^24 reaches the requested power in the simulation (check 'hr' and the hazards)", call. = FALSE)
  .sx_rc(r$rc, "simulation of the trial")
  o <- r$out
  o[is.nan(o)] <- NA_real_
  o
}

# the closed form of the same design, for comparison (Schoenfeld family, or Lakatos for features only that model has); NULL if none
.pw_closed_method <- function(s) {
  if (s$type == "rmst") return("royston_parmar")
  if (length(s$hr) > 1L || s$noncompliance > 0 || s$dropin > 0 || !is.null(s$strata))
    return(if (s$type %in% c("logrank", "cox") && is.null(s$sd_x) && s$r2 == 0) "lakatos")
  if (s$type == "subdistribution" && s$loss > 0) return(NULL)
  "schoenfeld"
}

# ---- computation (every number by the core) ---------------------------------------------------------------------------------
.pw_prob <- function(k, cut, haz, ncause, loss, a, f, integ, sub_hr) {
  r <- .C("SX_power_event_prob", as.integer(k), as.double(cut), as.double(haz), as.integer(ncause), as.integer(!is.null(loss)),
          if (is.null(loss)) double(1) else as.double(loss), as.double(a), as.double(f), as.integer(integ), as.double(sub_hr),
          prob = double(ncause), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "probability of an event")
  r$prob[1L]
}

# probabilities of an event of the compared cause by the analysis: control, experimental
.pw_event_probs <- function(s) {
  if (!is.null(s$prob_event)) return(s$prob_event)
  integ <- if (s$integration == "exact") 1L else 0L
  if (s$type %in% c("logrank", "cox")) {
    h <- s$survival; k <- length(h$cut); ls <- if (s$loss > 0) rep(s$loss, k)
    pc <- .pw_prob(k, h$cut, h$rate, 1L, ls, s$accrual, s$followup, integ, 1)
    if (!is.null(s$sd_x)) return(c(pc, pc))                                    # Hsieh & Lavori (2000): the hazard of the whole sample
    pe <- .pw_prob(k, h$cut, .sx_ew("mul", h$rate, s$hr), 1L, ls, s$accrual, s$followup, integ, 1)
    return(c(pc, pe))
  }
  m <- .pw_merge(s$survival, s$competing); k <- length(m$cut); ls <- if (s$loss > 0) rep(s$loss, k)
  hc <- as.double(rbind(m$r1, m$r2))                                           # row-major [piece, cause]
  pc <- .pw_prob(k, m$cut, hc, 2L, ls, s$accrual, s$followup, integ, 1)
  pe <- if (s$type == "cause_specific")                                        # Pintilie (2002): the hazard of the cause times hr
    .pw_prob(k, m$cut, as.double(rbind(.sx_ew("mul", m$r1, s$hr), m$r2)), 2L, ls, s$accrual, s$followup, integ, 1)
  else .pw_prob(k, m$cut, hc, 2L, NULL, s$accrual, s$followup, integ, s$hr)  # Latouche et al. (2004): F1 = 1 - (1 - F0)^hr
  c(pc, pe)
}

# events, power, subjects and rounded numbers of one closed-form row in one core call (sc_power_size); NaN = does not exist
.pw_size_core <- function(s, pr, power = NaN, events = NaN, n = NaN) {
  r <- .C("SX_power_size", if (s$method == "freedman") 1L else 0L, s$hr, s$ratio, if (is.null(s$sd_x)) NaN else s$sd_x, s$rho, s$r2,
          s$alpha, s$sides, as.double(power), as.double(events), as.double(n), if (is.null(pr)) NaN else pr[1L],
          if (is.null(pr)) NaN else pr[2L], out = double(10), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "events")
  o <- r$out
  o[is.nan(o)] <- NA_real_
  o
}

# the Lakatos (1988) model on `intervals` intervals of equal length over accrual + followup
.pw_lakatos <- function(s, power = NaN, n = NaN) {
  m <- s$intervals; total <- .sx_ew("add", s$accrual, s$followup)
  w <- .sx_ew("div", total, m)
  dt <- rep(w, m)
  ends <- .sx_ew("mul", seq_len(m), w); starts <- .sx_ew("mul", .sx_ew("sub", seq_len(m), 1), w)
  mid <- .sx_ew("mul", .sx_ew("sub", seq_len(m), 0.5), w)
  hr_t <- if (is.null(s$hr_times)) rep(s$hr, m) else .step_at(s$hr_times, s$hr, mid)
  haz <- if (is.null(s$strata)) list(s$survival) else s$strata$survival
  share <- if (is.null(s$strata)) 1 else s$strata$share
  hC <- unlist(lapply(haz, function(h) .step_at(h$cut, h$rate, mid)))
  hE <- .sx_ew("mul", hC, rep(hr_t, length(haz)))
  K <- m * length(haz)
  acc <- if (s$accrual > 0)                                                    # uniform entry: share of each interval in [0, accrual]
    .sx_ew("div", .sx_ew("sub", .sx_ew("pmin", ends, s$accrual), .sx_ew("pmin", starts, s$accrual)), s$accrual)
  r <- .C("SX_power_lakatos", as.integer(m), as.double(dt), as.integer(length(haz)), as.double(share), as.double(hE), as.double(hC),
          as.double(rep(s$loss, K)), as.double(rep(s$noncompliance, K)), as.double(rep(s$dropin, K)), as.integer(!is.null(acc)),
          if (is.null(acc)) double(1) else as.double(acc), as.double(s$q), as.double(s$alpha), as.integer(s$sides), as.double(power),
          as.double(n), out = double(5), seq = double(K * 14L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L) stop("the model gives no deaths or no difference between the groups (check 'hr' and the hazards)", call. = FALSE)
  if (r$rc == -2L) stop("the hazards are too large for the length of the intervals: increase 'intervals'", call. = FALSE)
  .sx_rc(r$rc, "Lakatos model")
  sq <- matrix(r$seq, ncol = 14L, byrow = TRUE,
               dimnames = list(NULL, c("time", "control_lost", "control_dead", "control_on_experimental", "control_on_control",
                                       "experimental_lost", "experimental_dead", "experimental_on_experimental",
                                       "experimental_on_control", "gamma", "xi", "rho", "theta", "phi")))
  det <- data.frame(stratum = rep(seq_along(haz), each = m), sq, check.names = FALSE)
  list(out = r$out, details = det)
}

# one row of the result
.pw_eval <- function(s, power = NaN, n = NaN, events = NaN, phi = NULL) {
  if (s$method == "royston_parmar") return(.pw_rmst_eval(s, power = power, n = n, phi = phi))
  if (s$method == "simulation") {
    cm <- .pw_closed_method(s)
    cf <- if (!is.null(cm)) { sc <- s; sc$method <- cm; sc$type <- if (cm == "lakatos") "logrank" else s$type
                              .pw_eval(sc, power = power, n = n)$row }
    if (s$type == "rmst") s$tau <- cf[["tau"]]                                 # "optimal": the horizon of the closed form
    o <- .pw_sim(s, power = if (is.nan(n)) power else NaN, n = n, n0 = if (is.nan(n) && !is.null(cf)) cf[["n_total"]] else NaN)
    nt <- o[8L]; ne <- o[9L]
    return(list(row = c(power = o[1L], events = o[3L], n_total = nt, n_control = .sx_ew("sub", nt, ne), n_experimental = ne,
                        prob_control = NA_real_, prob_experimental = NA_real_, prob_event = .sx_ew("div", o[3L], nt),
                        power_se = o[2L], events_q1 = o[4L], events_median = o[5L], events_q3 = o[6L], failed = o[7L],
                        closed_form = if (is.null(cf)) NA_real_ else if (is.nan(n)) cf[["n_total"]] else cf[["power"]],
                        if (s$type == "rmst") c(tau = s$tau)),
                rounded = c(.sx_ew("ceiling", o[3L]), .sx_ew("sub", nt, ne), ne, nt), details = NULL, closed_method = cm))
  }
  if (s$method == "lakatos") {
    q <- s$q; qc <- .sx_ew("complement", q)
    if (is.null(s$survival) && is.null(s$strata)) stop("method = \"lakatos\" needs 'survival' (or 'strata') and 'followup'", call. = FALSE)
    L <- .pw_lakatos(s, power = power, n = n)
    o <- L$out; nt <- o[2L]
    return(list(row = c(power = o[3L], events = o[1L], n_total = nt, n_control = .sx_ew("mul", nt, qc),
                        n_experimental = .sx_ew("mul", nt, q), prob_control = o[5L], prob_experimental = o[4L],
                        prob_event = .sx_ew("div", o[1L], nt)), details = L$details))
  }
  pr <- if (!is.null(s$prob_event) || !is.null(s$survival)) .pw_event_probs(s)
  if (!is.null(pr) && all(pr == 0))
    stop("no event of the compared cause can occur by the analysis (check the hazards, 'accrual' and 'followup')", call. = FALSE)
  if (!is.nan(n) && is.null(pr))
    stop("the power for a number of subjects needs the probability of an event: give 'survival' and 'followup', or 'prob_event'", call. = FALSE)
  o <- .pw_size_core(s, pr, power = if (is.nan(events) && is.nan(n)) power else NaN, events = events, n = n)
  list(row = c(power = o[1L], events = o[2L], n_total = o[3L], n_control = o[4L], n_experimental = o[5L],
               prob_control = if (is.null(pr)) NA_real_ else pr[1L], prob_experimental = if (is.null(pr)) NA_real_ else pr[2L],
               prob_event = o[6L]), rounded = o[7:10], details = NULL)
}

.pw_object <- function(cl, kind, s, rows) {
  m <- do.call(rbind, lapply(rows, `[[`, "row")); nm <- colnames(m)
  if (kind == "sample_size") {
    rd <- if (s$method == "lakatos") {                                       # the closed forms return their rounded numbers
      e <- .sx_ew("ceiling", m[, "events"]); nc <- .sx_ew("ceiling", m[, "n_control"]); ne <- .sx_ew("ceiling", m[, "n_experimental"])
      cbind(e, nc, ne, .sx_ew("add", nc, ne))
    } else do.call(rbind, lapply(rows, `[[`, "rounded"))
    m <- cbind(m, matrix(rd, nrow = nrow(m)))
    nm <- c(nm, "events_rounded", "n_control_rounded", "n_experimental_rounded", "n_total_rounded")
  }
  dimnames(m) <- NULL
  cols <- vector("list", ncol(m))
  for (j in seq_along(cols)) cols[[j]] <- m[, j]
  res <- structure(cols, names = nm, row.names = .set_row_names(nrow(m)), class = "data.frame")
  det <- rows[[1L]]$details
  if (!is.null(det) && length(rows) > 1L)
    det <- do.call(rbind, lapply(seq_along(rows), function(i) data.frame(row = i, rows[[i]]$details, check.names = FALSE)))
  SurvXPower(model_call = cl, kind = kind, settings = s, result = res, details = det)
}

# ---- methods -------------------------------------------------------------------------------------------------------------
# the source of a method's numbers, as printed
.pw_how <- function(s, method) {
  switch(method, schoenfeld = switch(s$type, cause_specific = "Pintilie 2002", subdistribution = "Latouche et al. 2004",
                                     if (!is.null(s$sd_x) || s$r2 != 0) "Hsieh & Lavori 2000" else "Schoenfeld 1983"),
         freedman = "Freedman 1982", lakatos = "Lakatos 1988 Markov model",
         royston_parmar = paste0("Royston & Parmar 2013; variance inflation from ", s$phi_reps, " draws of ", s$phi_size,
                                 " subjects per group, ", .pw_rmst_est_label(s)),
         simulation = paste0("simulation of ", s$nsim, " trials; analysis: ", .pw_test_label(s$test, s)))
}

.pw_title <- function(x) {
  s <- x@settings
  what <- switch(s$type, rmst = "the difference of the restricted mean survival times", logrank = "the log-rank test", cox = if (is.null(s$sd_x)) "the score test of the Cox model" else "the score test of one covariate of the Cox model",
                 cause_specific = "the cause-specific hazard of the compared cause", subdistribution = "the subdistribution hazard of the compared cause")
  how <- .pw_how(s, s$method)
  if (s$method == "simulation")
    what <- switch(s$type, rmst = "the difference of the restricted mean survival times", logrank = "a comparison of survival", cox = if (is.null(s$sd_x)) "a comparison of survival" else
                     "the effect of one covariate", cause_specific = "the cause-specific hazard of the compared cause",
                   subdistribution = "the subdistribution hazard of the compared cause")
  hr <- if (length(s$hr) == 1L) format(.sx_signif(s$hr, 4L)) else paste0(paste(format(.sx_signif(s$hr, 4L)), collapse = ", "), " from times ",
                                                                     paste(format(s$hr_times), collapse = ", "))
  c(paste0(if (x@kind == "sample_size") "Sample size" else "Power", " for ", what, " (", how, ")"),
    if (is.null(s$sd_x))
      paste0("  hazard ratio (experimental / control) ", hr, "; ", if (s$sides == 2L) "two" else "one", "-sided alpha ", format(s$alpha),
             "; allocation ", format(s$ratio), ":1 (experimental:control)",
             if (s$rho != 0) paste0("; correlation with another covariate ", format(s$rho)),
             if (s$r2 != 0) paste0("; R-squared with the other covariates ", format(s$r2)))
    else paste0("  hazard ratio per unit of the covariate ", hr, "; standard deviation of the covariate ", format(.sx_signif(s$sd_x, 4L)), "; ",
                if (s$sides == 2L) "two" else "one", "-sided alpha ", format(s$alpha),
                if (s$r2 != 0) paste0("; R-squared with the other covariates ", format(s$r2))),
    if (!is.null(s$followup)) paste0("  entry over ", format(s$accrual), ", further follow-up ", format(s$followup),
                                     if (s$loss > 0) paste0("; loss hazard ", format(.sx_signif(s$loss, 4L))),
                                     if (s$noncompliance > 0) paste0("; noncompliance hazard ", format(.sx_signif(s$noncompliance, 4L))),
                                     if (s$dropin > 0) paste0("; drop-in hazard ", format(.sx_signif(s$dropin, 4L))),
                                     if (!is.null(s$strata)) paste0("; ", length(s$strata$share), " strata"),
                                     if (!(s$method %in% c("lakatos", "simulation"))) paste0("; probability of an event by ", s$integration,
                                                                       if (s$integration == "exact") " integration" else "'s rule")),
    if (s$type == "rmst")
      paste0("  restricted mean up to tau ", if (is.numeric(s$tau) && length(s$tau) == 1L) format(.sx_signif(s$tau, 4L)) else if (is.numeric(s$tau))
               paste0("chosen to ", if (x@kind == "sample_size") "minimise the number of subjects" else "maximise the power", " among ",
                      length(s$tau), " given values") else
               paste0("chosen to ", if (x@kind == "sample_size") "minimise the number of subjects" else "maximise the power",
                      " on 51 points from ", format(.sx_signif(if (s$followup > 0) s$followup else .sx_ew("div", .sx_ew("add", s$accrual, s$followup), 51), 4L)),
                      " to ", format(.sx_signif(.sx_ew("add", s$accrual, s$followup), 4L)), " (Royston & Parmar 2013)")))
}

.pw_rmst_est_label <- function(s) if (identical(s$rmst_estimator, "km")) "Kaplan-Meier integration" else "Royston-Parmar model with 3 df per group"

.pw_test_label <- function(test, s = NULL) switch(test, logrank = "log-rank test", cox_score = "score test of the Cox model",
                                                   cox_wald = "Wald test of the Cox model", gray = "Gray's test",
                                                   fg_wald = "Wald test of the Fine-Gray model, robust variance",
                                                   rmst = paste0("difference of the restricted means at tau (", .pw_rmst_est_label(s), ")"))

.pw_lines <- function(x) {
  r <- x@result; s <- x@settings
  if (s$type == "roc") return(.roc_power_lines(x))
  grp <- is.null(s$sd_x); sim <- s$method == "simulation"
  tab <- data.frame(power = .num(r$power), events = .num(r$events, 1L), n_control = .num(r$n_control, 1L),
                    n_experimental = .num(r$n_experimental, 1L), n_total = .num(r$n_total, 1L), prob_event = .num(r$prob_event),
                    stringsAsFactors = FALSE)
  if (sim) tab <- data.frame(tab[1L], power_se = .num(r$power_se), tab[-1L], stringsAsFactors = FALSE)
  rp <- s$method == "royston_parmar"
  if (rp && x@kind == "power") tab <- data.frame(tab[1L], power_se = .num(r$power_se), tab[-1L], stringsAsFactors = FALSE)
  if (rp && x@kind == "sample_size") tab <- data.frame(tab[1:5], n_se = .num(r$n_se, 1L), tab[-(1:5)], stringsAsFactors = FALSE)
  if (!grp) tab$n_control <- tab$n_experimental <- NULL
  out <- c(.pw_title(x), "", .table_lines(tab))
  if (x@kind == "sample_size") {
    rt <- data.frame(power = .num(r$power), events = format(r$events_rounded), n_control = format(r$n_control_rounded),
                     n_experimental = format(r$n_experimental_rounded), n_total = format(r$n_total_rounded), stringsAsFactors = FALSE)
    if (!grp) rt$n_control <- rt$n_experimental <- NULL
    if (all(is.finite(r$n_total))) out <- c(out, "", if (grp) "Rounded up (each group separately):" else "Rounded up:", .table_lines(rt))
  }
  if (all(!is.finite(r$n_total))) out <- c(out, "", "Numbers of subjects need the probability of an event: give 'survival' and 'followup', or 'prob_event'.")
  if (rp) {
    f4 <- function(v) paste(format(.sx_signif(v, 4L)), collapse = ", ")
    out <- c(out, "", paste0("Horizon tau: ", f4(r$tau)),
             paste0("Restricted mean survival time: control ", f4(r$rmst_control), "; experimental ", f4(r$rmst_experimental),
                    "; difference ", f4(r$rmst_difference)),
             paste0("Restricted standard deviation: control ", f4(r$rsdst_control), "; experimental ", f4(r$rsdst_experimental)),
             paste0("Variance inflation by censoring (phi): control ", f4(r$phi_control), "; experimental ", f4(r$phi_experimental),
                    "; failed Monte Carlo draws ", paste(format(r$failed), collapse = ", ")),
             if (x@kind == "sample_size") "n_se: Monte Carlo standard error of n_total; power_se in power_surv() is that of the power."
             else "power_se: Monte Carlo standard error of the power from the draws of phi.",
             paste0("Random numbers: rng = \"", s$rng, "\", seed ", format(as.integer(s$seed)), "."))
  }
  if (sim && s$type == "rmst") out <- c(out, "", paste0("Horizon tau: ", paste(format(.sx_signif(r$tau, 4L)), collapse = ", ")))
  if (sim) {
    cm <- .pw_closed_method(s)
    out <- c(out, "", paste0("Events per simulated trial (quartiles): ", paste(.num(r$events_q1, 1L), .num(r$events_median, 1L),
                                                                               .num(r$events_q3, 1L), sep = ", ", collapse = "; ")),
             paste0("Trials whose analysis failed (counted as not rejected): ", paste(format(r$failed), collapse = ", ")),
             if (!is.null(cm)) paste0("Closed form for the same design (", .pw_how(s, cm), "): ", if (x@kind == "sample_size") paste0("n_total ", paste(.num(r$closed_form, 1L), collapse = ", "))
                                      else paste0("power ", paste(.num(r$closed_form), collapse = ", ")))
             else "No closed form applies to this design.",
             paste0("Random numbers: rng = \"", s$rng, "\", seed ", format(as.integer(s$seed)), "."))
  }
  out
}

S7::method(print, SurvXPower) <- function(x, ...) {
  cat(c(.pw_lines(x), "", .method_lines(.method_keys(x))), sep = "\n")
  invisible(x)
}

S7::method(summary, SurvXPower) <- function(object, ...) {
  tabs <- list(result = object@result)
  if (!is.null(object@details)) tabs$details <- object@details
  FitSummary(model_call = object@model_call, coefficients = NULL, tables = tabs, text = .pw_lines(object))
}

S7::method(as.data.frame, SurvXPower) <- function(x, ...) x@result

# power on a grid of total numbers of subjects (what = "n") or of hazard ratios (what = "hr"), from the first row of the result
.pw_curve <- function(x, what = c("n", "hr"), points = if (x@settings$method %in% c("simulation", "royston_parmar")) 12L else 40L) {
  what <- match.arg(what)
  s <- x@settings; r <- x@result[1L, ]
  by_events <- !is.finite(r$n_total)
  base <- if (by_events) r$events else r$n_total
  if (s$type == "rmst") s$tau <- r$tau                                           # the horizon of the result, not chosen again
  phi <- if (s$method == "royston_parmar" && what == "n") c(r$phi_control, r$phi_experimental)  # the same factors for every n
  ev <- function(ss, v) {
    o <- if (by_events) .pw_eval(ss, events = v) else .pw_eval(ss, n = v, phi = phi)
    o$row[["power"]]
  }
  if (what == "n") {
    g <- .sx_seq(.sx_ew("mul", base, 0.2), .sx_ew("mul", base, 2), points)
    return(data.frame(x = g, power = vapply(g, function(v) ev(s, v), numeric(1)), label = if (by_events) "events" else "total number of subjects"))
  }
  if (length(s$hr) > 1L) stop("plot(what = \"hr\") needs a constant hazard ratio; this design has a hazard ratio that changes with time", call. = FALSE)
  lh <- .sx_ew("log", s$hr)
  g <- .sx_ew("exp", .sx_seq(.sx_ew("mul", lh, 2), .sx_ew("mul", lh, 0.05), points))
  data.frame(x = g, power = vapply(g, function(h) { ss <- s; ss$hr <- h; ev(ss, base) }, numeric(1)),
             label = paste0("hazard ratio (", if (by_events) "events " else "n ", format(.sx_signif(base, 4L)), ")"))
}

# ---- plots (project rule 15): power against n / events and the hazard ratio; size against the hazard ratio and the power -----------
# the required size (subjects, or events when the subjects are not defined) for a power, for the first row of the result
.pw_size_at <- function(s, base_row, power) {
  o <- .pw_eval(s, power = power)$row
  if (is.finite(o[["n_total"]])) o[["n_total"]] else o[["events"]]
}

.pw_plot_spec <- function(x, what) {
  s <- x@settings; r <- x@result[1L, ]
  if (s$type == "roc") return(.roc_power_spec(x, what))
  by_events <- !is.finite(r$n_total)
  unit <- if (by_events) "Number of events" else "Total number of subjects"
  if (what %in% c("size_hr", "size_power") && !(s$method %in% c("schoenfeld", "freedman", "lakatos")))
    stop("plot(what = \"", what, "\") draws the size needed on a grid and is available for the closed-form methods ('schoenfeld', 'freedman', 'lakatos'); ",
         "this result was computed by method = \"", s$method, "\". Use what = \"n\" or what = \"hr\" for the power", call. = FALSE)
  test <- switch(s$type, logrank = "log-rank test", cox = "score test of the Cox model", cause_specific = "cause-specific hazard",
                 subdistribution = "subdistribution hazard", rmst = "restricted mean survival time")
  sub <- paste0(test, "; ", .pw_how(s, s$method), "; ", if (s$sides == 2L) "two" else "one", "-sided alpha = ", format(s$alpha),
                if (is.null(s$sd_x)) paste0("; hazard ratio ", if (length(s$hr) == 1L) format(.sx_signif(s$hr, 4L)) else "changing with time"))
  tgt <- r$power
  hr_label <- if (is.null(s$sd_x)) "Hazard ratio (experimental over control)" else "Hazard ratio per unit of the covariate"
  if (what %in% c("n", "hr")) {
    d <- .pw_curve(x, what)
    ref <- if (what == "n") (if (by_events) r$events else r$n_total) else s$hr[1L]
    return(list(x = d$x, y = d$power, xlab = if (what == "n") unit else hr_label, ylab = "Power",
                title = if (what == "n") paste0("Power against the ", tolower(unit)) else "Power against the hazard ratio",
                sub = sub, logx = what == "hr", logy = FALSE, ylim = c(0, 1), point = c(ref, tgt),
                hline = tgt, hlab = paste0("power ", format(.sx_signif(tgt, 3L))), nul = if (what == "hr") 1))
  }
  pts <- 30L
  if (what == "size_hr") {
    if (length(s$hr) > 1L) stop("plot(what = \"size_hr\") needs a constant hazard ratio; this design has a hazard ratio that changes with time", call. = FALSE)
    lh <- .sx_ew("log", s$hr)
    g <- .sx_ew("exp", .sx_seq(.sx_ew("mul", lh, 2), .sx_ew("mul", lh, 0.4), pts))
    y <- vapply(g, function(h) { ss <- s; ss$hr <- h; .pw_size_at(ss, r, tgt) }, numeric(1))
    return(list(x = g, y = y, xlab = hr_label, ylab = unit,
                title = paste0(unit, " needed against the hazard ratio"), sub = paste0(sub, "; power ", format(.sx_signif(tgt, 3L))),
                logx = TRUE, logy = TRUE, ylim = NULL, point = c(s$hr, if (by_events) r$events else r$n_total), hline = NULL, nul = NULL))
  }
  g <- .sx_seq(0.5, 0.99, pts)
  y <- vapply(g, function(p) .pw_size_at(s, r, p), numeric(1))
  list(x = g, y = y, xlab = "Power", ylab = unit, title = paste0(unit, " needed against the power"), sub = sub,
       logx = FALSE, logy = FALSE, ylim = NULL, point = c(tgt, if (by_events) r$events else r$n_total), hline = NULL, nul = NULL)
}

.pw_labels <- function(sp, title, subtitle, xlab, ylab) {
  r <- .sx_override(list(title = sp$title, sub = sp$sub, xlab = sp$xlab, ylab = sp$ylab), title, subtitle, xlab, ylab)
  sp["title"] <- list(r$title); sp["sub"] <- list(r$sub); sp["xlab"] <- list(r$xlab); sp["ylab"] <- list(r$ylab)
  sp
}

.pw_plot_what <- c("n", "hr", "size_hr", "size_power")

.pw_plot_impl <- function(x, what = .pw_plot_what, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  what <- match.arg(what, .pw_plot_what)
  sp <- .pw_plot_spec(x, what); series <- sp$ylab
  sp <- .pw_labels(sp, title, subtitle, xlab, ylab)
  top <- 3.6 + .gs_top_extra(list(sub = sp$sub), 85)
  op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, top, 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  lg <- paste0("", if (sp$logx) "x", if (sp$logy) "y")
  yl <- if (is.null(sp$ylim)) range(c(sp$y[is.finite(sp$y)], sp$point[2L])) else sp$ylim
  .sx_canvas(list(...), sp$x, sp$y, type = "n", xlab = "", ylab = if (is.null(sp$ylab)) "" else sp$ylab, ylim = yl, las = 1, log = lg)
  .sx_mtext(sp$xlab, side = 1, line = 2.6)
  .gs_top(list(title = sp$title, sub = sp$sub), cex_sub = 0.7, width = 85)
  if (!is.null(sp$hline)) .sx_abline(h = sp$hline, col = "grey60", lty = 3)
  if (!is.null(sp$nul)) .sx_abline(v = sp$nul, col = "grey60", lty = 3)
  graphics::lines(sp$x, sp$y, lwd = 2, col = .gs_okabe[["eff"]])
  graphics::points(sp$point[1L], sp$point[2L], pch = 16, cex = 1.3, col = .gs_okabe[["fut"]])
  .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                   legend = c(series, "Planned design",
                              if (!is.null(sp$hline)) sp$hlab else if (!is.null(sp$nul)) "no effect (hazard ratio 1)"),
                   col = c(.gs_okabe[["eff"]], .gs_okabe[["fut"]], if (!is.null(sp$hline) || !is.null(sp$nul)) "grey60"),
                   lty = c(1, NA, if (!is.null(sp$hline) || !is.null(sp$nul)) 3), pch = c(NA, 16, if (!is.null(sp$hline) || !is.null(sp$nul)) NA), lwd = c(2, NA, 1))
  invisible(x)
}

S7::method(plot, SurvXPower) <- function(
    x,
    what = .pw_plot_what,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) .sx_plot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .pw_plot_impl(x, what = what, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))


.pw_autoplot_impl <- function(object, what = .pw_plot_what, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what, .pw_plot_what)
  sp <- .pw_plot_spec(object, what); series <- sp$ylab
  sp <- .pw_labels(sp, title, subtitle, xlab, ylab)
  note <- if (!is.null(sp$hline) && !is.null(sp$nul)) paste0("; dotted lines: ", sp$hlab, " and no effect (hazard ratio 1)") else if (!is.null(sp$hline)) paste0("; dotted line: ", sp$hlab) else if (!is.null(sp$nul)) "; dotted line: no effect (hazard ratio 1)"
  subt <- if (is.null(sp$sub)) NULL else paste(strwrap(paste0(sp$sub, if (inherits(subtitle, "sx_auto")) note), 75), collapse = "
")
  d <- data.frame(x = sp$x, y = sp$y, series = series); pt <- data.frame(x = sp$point[1L], y = sp$point[2L], series = "Planned design")
  cols <- stats::setNames(c(.gs_okabe[["eff"]], .gs_okabe[["fut"]]), c(series, "Planned design"))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    (if (!is.null(sp$hline)) ggplot2::geom_hline(yintercept = sp$hline, colour = "grey60", linetype = 3) else NULL) +
    (if (!is.null(sp$nul)) ggplot2::geom_vline(xintercept = sp$nul, colour = "grey60", linetype = 3) else NULL) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$series), linewidth = 0.9) +
    ggplot2::geom_point(data = pt, ggplot2::aes(colour = .data$series), size = 3, shape = 16) +
    ggplot2::scale_colour_manual(values = cols, name = NULL, breaks = names(cols),
                                 guide = ggplot2::guide_legend(override.aes = list(linetype = c(1, 0), shape = c(NA, 16)))) +
    (if (sp$logx) ggplot2::scale_x_log10() else NULL) + (if (sp$logy) ggplot2::scale_y_log10() else NULL) +
    ggplot2::labs(x = sp$xlab, y = sp$ylab, title = sp$title, subtitle = subt) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top")
  if (!is.null(sp$ylim)) g <- g + ggplot2::coord_cartesian(ylim = sp$ylim)
  g
}

S7::method(autoplot, SurvXPower) <- function(
    object,
    what = .pw_plot_what,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .pw_autoplot_impl(object, what = what, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
}

