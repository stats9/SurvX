# SurvX 1.4.0

- `model_scan()`: the column `checks` tests proportional subdistribution hazards of the Fine-Gray models too (`ph_test()`), and says "constant effects not tested" for the models whose assumption of effects that are constant over time is not
  tested here (parametric, cure, frailty, direct and penalised models). Such models had "ok" before, which could be read as a passed test.
- `model_guide()`:
  - Correction: for covariates without proportional hazards the proposed call `parsurv(..., anc = list(shape = ))` stopped with an error for every baseline except Weibull and Gompertz. The parameter now fits the baseline (`shape`, `scale` or
    `gamma1`), and without a chosen family the call is a Royston-Parmar spline.
  - With one event type, `goal = "prediction"` and numeric covariates without proportional hazards, `parsurv()` with effects that change over time is recommended and `cox()` is the alternative, because a Cox model with `tt()` has no
    `predict()`. `compare = TRUE` includes this model.
- A model that did not converge gives a warning when something is computed from it: `predict()`, `plot()`, `simulate()`, `adjusted_risk()`, `assess()`, `cif_data()`, `cif_plot()`, `cif_coherent()`, `cindex()`, `decision_curve()`,
  `hazard_plot()`, `predictive_bound()`, `roc_curve()`, `term_value()` and `tt_effect()`. The warning comes once for each call and names the model in a list.
- `predictive_bound()`: a warning says what the level rests on when `fit` is also the outcome model (`method = "aipcw"` or `"cor"` without `incidence`), because the function cannot see in which population `fit` was developed.
  `incidence = fit` states that it is the population of the calibration data: same result, no warning.
- No numerical result changed.

# SurvX 1.3.0

- Less computing time for large data; the results are equal to those of the former version up to rounding (relative differences below 1e-11). Times before and now on one computer:
  - `fg(censoring = ~x)`: 32,000 subjects, 9.4 s and 0.06 s for a binary covariate of the censoring model, 9.4 s and 0.4 s for a continuous one. Subjects with the same censoring covariates are taken together, and the pairs of
    subject and event time are no longer kept in memory.
  - `directcif(estimation = "weighted")` with the links `"PO"` and `"GOR"`: 16,000 subjects, 2.8 s and 0.11 s, 4.9 s and 0.20 s, the variance with the censoring term included. The time is linear in the number of subjects, except for
    spline baselines and for weights from a model of the censoring time, which take as long as before.
  - `predict()` of a Cox `csc()` model: 50,000 subjects at two times, 0.5 s and 0.06 s; 4000 subjects at 50 times, 27 ms and 12 ms. `adjusted_risk()` with 100 bootstrap samples,
    4000 subjects: 5.1 s and 2.9 s.
  - `compare_models()`: five folds, 16,000 subjects, 15.5 s and 3.9 s.

# SurvX 1.2.1

- An example data set is no longer part of the package; the examples that used it are based on simulated data. No function and no result changed.

# SurvX 1.2.0

- `predictive_bound(incidence = )`: a second model of the cumulative incidence, fitted in the population of the calibration data, for bounds of a model that was developed in another population. The model given as `fit` then only
  defines the bounds, and the augmented method keeps its level when either the censoring model or this local outcome model is correct. Without the argument nothing changes.

# SurvX 1.1.0

- `cifreg_binom(exposure = )`: joint model of the cumulative incidences of all causes (Tanaka and Scheike 2026) with one effect of an exposure on every cause: risk ratio, odds ratio or subdistribution hazard ratio
  (`effect`), also different for the causes. Any number of causes and of exposure levels, effect modifiers (`modifiers`), one or several times with effects common to the times (`constant = TRUE`) or separate with Wald tests of their
  equality; case weights, clusters and all censoring models. The fitted risks of the causes add up to less than 1. `cifmodeling::polyreg()`, 978 subjects: 4.4 s, here 0.01 s.
- `cifreg_binom(link = "log")`: risk ratios for the model of one cause.
- `adjusted_risk()` takes models of `cifreg_binom()`: standardised risks at the times of the fit with standard errors from the influence function, without a bootstrap (`B = 0`; all subjects, the treated or the controls), equal to
  `mets::binregG()`; also for the joint model of all causes. The figure shows points with intervals.
- `sim_study()`: `targets = "cif"` with `cifreg_binom()` or `pseudo_glm()` gave an empty table without a message; the risks at the times of the fit are compared with the truth now. A method that gives none of the targets, and a
  target that no method gives, are told in a warning; a study in which no method gives any target stops before the first replicate. A model of one cause is compared with the truth of its own `cause`.
- `sx_model("cifreg_binom")` and `sx_model("pseudo_glm")` for `compare_models()` and `model_scan()`: fitted at the times of the comparison. `model_scan()` scores them at the requested times, without an integrated score or a rank.
- `model_guide()`: with competing events, the risk asked and the effect as the aim, `cifreg_binom()` comes first when subdistribution hazards are not proportional, with a categorical variable as `exposure`; a note
  tells for how many subjects separate `fg()` models of all causes give incidences that add up to more than 1.
- **Numerical change** `directcif(estimation = "constrained")` without `cond`: the time to a competing event has a Weibull distribution; before, it had the modified logistic distribution, which has no maximum of the likelihood when the timing is
  close to exponential. `cond = "logistic"` gives the former results. Calls that name `cond` and the other estimators do not change.
- `directcif()` takes less time for large data, with the same results up to rounding: 20,000 subjects, two causes and two covariates: `estimation = "weighted"` 0.1 s instead of 0.5 s (spline baseline: 0.1 s instead of 1.4 s), `"joint"` and
  `"constrained"` about two thirds of the time. The variance with the censoring term under the proportional subdistribution hazards link is computed in a time that is linear in the number of subjects. New argument
  `threads` (default 2) for more than 2048 subjects; the results do not depend on it.
- `directcif(estimation = "constrained")`: when a fit with `cond = "logistic"` does not converge because the timing of a competing cause is close to exponential, the printed output names the parameter that runs to
  minus infinity and the family that contains the exponential distribution (`cond = "weibull"`).
- `turnbull()` takes about 0.2 ms less per fit (a fifth of the time for a few hundred subjects), with identical results; the record of the settings and the check of the arguments, common to all model functions, take less time.
- Risks predicted by `csc()` are at most 1: the sum over the event times could pass 1 by rounding (less than 1e-12), and `risk_input()`, `assess()` and `compare_models()` then refused the prediction.
- `sim_surv(truth_at = )` takes any number of rows; more than 50 were refused with the message that `truth_at` was needed. Only the default, the distinct rows of the data, is limited to 50.
- `cox()`, `csc()` and `fg()`, also with `frailty()`, and the landmark supermodels fit a model that consists of `offset()` (or `cause_offset`) alone, for example `~ offset(lp)` with the linear predictor of a published model: only the baseline (and the frailty variance) is estimated, and predictions, standard errors, figures, residuals, `anova()`, `assess()`, `compare_models()`, `model_scan()`, `term_value()` and `adjusted_risk()` work as for other models. Such calls were refused before. `ph_test()` and `time_effects()` need covariates and say so.
- `landmark(model = "csc")` takes `offset()`, and `predictive_bound()` takes a model with `offset()`. The printed frailty models of `cox()` and `fg()` show the offset.
- The help of `calibration()` states how the interval of the observed/expected ratio behaves.

# SurvX 1.0.2

- The regression models need less memory for large data, with the same results and slightly less time: the preparation of the data makes fewer copies (`cox()` with 1,000,000 rows and 20 covariates: a peak of about 570 MB instead of 1,000 MB).
- Six vignettes are stored with their output; their sources are in `vignettes/source`.

# SurvX 1.0.1

- **Numerical change** `predict(type = "survival", se = TRUE)` and the curves of `parsurv()`, `cure()` and (overall survival) `csc()` with parametric baselines: standard errors at very early times, where the survival probability is close to 1, lost digits (relative error 1e-8 for 1 - S = 3e-6, up to a few percent below 1e-10, other digits
  on other systems); the differences of the delta method are now taken from
  the cumulative hazards or from 1 - S. The cumulative hazard of `cure()` at such times has all digits too. Elsewhere the results agree to about 1e-10. The standard errors of the overall survival of `csc()` take about a quarter of the time.
- **Numerical change** `roc_curve(smooth = "binormal")`: the negative predictive value at the upper end of the curve (sensitivity within about 1e-12 of 1) lost digits, and was 1 or `NaN` at the last points; it is
  computed from the complementary probabilities. Elsewhere nothing changes.
- **Numerical change** deviance residuals next to zero (martingale residual below about 1e-7 in size) had few right digits and could be `NaN` on Apple silicon; they are computed by a series. Other residuals agree to
  about 1e-13.
- The compiled routines are called by their registered symbols only (`R_forceSymbols`), as R-devel recommends.
- The results are the same on processors with a fused multiply-add (Apple silicon) as on others: products and sums are rounded one after the other.
- **Numerical change** `ph_test()` with covariates that are nearly the same (two columns that differ by less than about 1e-3 of their size): the global test and the tests of terms with several columns lost digits, down to a wrong
  value (difference 1e-6: 3.49 instead of 4.06 for a Fine-Gray model, 22% wrong for a Cox model). They are now computed in orthogonal covariates with the same span and are right to about 1e-9. Other data: nothing changes.
- `parsurv()`: a fit whose data hold no information (for example interval-censored times whose intervals are all very wide) is marked as not reliable; before, the log-normal model could end as converged with
  standard errors above 1e5. The estimates are the same.
- Three new vignettes: effects that change over time, monitoring a trial and enlarging it on the way, and the correspondence with the calls of other packages. The other fifteen were checked against the present
  functions and output.
- `roc_curve(definition = "incident", estimator = "local")` takes much less time for large data (8000 subjects: 7 s instead of 6 minutes); the results are the same up to the accuracy of the iteration.
- `monitor_plot()` and `adaptive_plot()` with the base engine return their input invisibly, as their help says; it was printed after the figure.
- `assess()`: when the predictions of a model have the wrong shape, the message says that `predict =` takes the function that computes them.
- `report(x)` without `file` writes the report to a temporary file and tells its name; an interactive session shows it at once (R: viewer or browser; Python: browser), and it is deleted when the session
  ends. A report is kept only where `file` names a place; before, a call without `file` stopped.
- `aj(test = "ks")` names the printed column `95% band of the difference` (before: `95% band`) and explains it in one line. The numbers are the same.
- Base figures: `hazard_plot()` with one cause writes its title above the name of the cause, not over it; the legend of the power, group-sequential and adaptive designs no longer covers the axis title, a
  caption of several lines stands between the two, and titles, subtitles and legends fit in narrow figures. `cif_plot(engine = "ggplot2")`: the interval of a step curve is one area without vertical stripes.
- `calibration(smoother = "none")`: groups, observed/expected and their intervals without the smooth curve, for large data (50000 subjects: about 3 ms instead of 90 ms); ICI, E50 and E90 are missing.
- Faster, with the same results up to rounding: `assess()` with competing risks (time order and null risk computed once), `adjusted_risk(method = "ipw")` (one sort for the weighted estimate; the standard errors without clusters no longer depend on the number of times), the curves of the
  pairs of `roc_multiclass()`, `calibration()`, and the ordering of large data in all functions.
- `km()` takes about 40% of the time for large data (200000 subjects: 27 ms instead of 67 ms); the estimates are the same, the limits up to rounding (4e-16).
- `aj()` takes less than half of the time for large data (200000 subjects: 54 ms instead of 143 ms); the estimates are the same, the limits up to rounding (6e-15).
- `assess()`, `compare_models()` and `term_value()` no longer warn of predictions in the wrong direction when a model predicts the same for everybody (AUC 0.5 up to rounding).
- **Numerical change** `time_effects()` of an `fg()` fit, and `fg()` with `frailty()` together with `strata()`, `offset()`, `weights` or `censoring_strata`, when times are tied and there is no delayed entry: the
  weights of the subjects with a competing event are now those of Fine and Gray (1999), as in `fg()` itself and in `cmprsk::crr()`; before, the form for delayed entry was used, which differs when times are tied. In the
  MGUS data (times in months) the coefficients change by up to 4e-4 and the chi-square of the screening from 21.14 to 21.16, the value of `ph_test()`. Without ties, and with delayed entry, nothing changes.
- **Numerical change** `turnbull()`: subjects with equal intervals are counted once with their number, which makes the fit and above all the bootstrap much faster (50000 subjects with ties, `B = 200`: about 0.2 s
  instead of more than a minute). The iterations add in another order and may stop one or two steps earlier or later; estimates change by less than 1e-8, the tolerance of the convergence criterion.
- Invalid input (every argument of about 150 calls replaced by 27 values without a meaning, `validation/suite/invalid_inputs.R` and `.py`, the same cases in both languages): values that were accepted are refused, and the
  messages name the argument and what is allowed.
- Accepted before and refused now: `cindex(times = 0)`; `csc(scale = "zzz")` with Cox baselines; `decision_curve()` of models with only one of `time` and `status`; `directcif(constraint = TRUE)` without joint
  estimation; empty `knots` and `cuts`; a `score` of the wrong length in `assess()` when no measure asked for reads it; a matrix as `time`; `sim_surv(truth_at = )` without rows; `model_guide(cause = 0)`.
- Messages: a wrong choice is refused as `ties must be one of "efron", "breslow"` (before: `'arg' should be one of`); a name that is no column as `time = 'zzz' is not a column of data`; limits of whole numbers (`threads` 1024,
  `df` 10000, `n` 1e8, others 2147483647) are stated instead of an overflow, a lack of memory or a crash (`lty = 1e10` ended R); the messages of the group-sequential and adaptive designs, of `gray_test()`, `logrank_test()`,
  `area_test()`, `rmtl_test()` and `report()` name the argument.
- Corrected: `weights()` of `adjusted_risk()` gives the weights of the treatment model again; since the version of 2026-12-25 it said that it is not defined.
- `report()` takes the results of `assess()`, `compare_models()` and `model_guide()`: one HTML file with the summary, every figure that the result has, the tables, the methods in words, the
  settings, the call and the references.
- `methods_used()` of `compare_models()` records a model as its call (`sx_model("csc", baseline = "weibull")`), not as the source of a function.
- `model_scan()` prints a ranking that explains itself: the rows are in the order of the score (a model with a worse score could stand above a better one), `near best` marks the models within one standard error, IPA is in
  percent as in `assess()`, models near the best that predict no better than no covariates are named, the columns are explained, the reason is given for every model that could not be fitted, and `goal = "effect"` prints the
  effects. With a horizon or a time after the last observed time the reading says NOT RELIABLE and names no best model. The numbers of `as.data.frame()` are the same.
- `model_guide()` starts with the answer in short. Where proportional hazards are not supported for a covariate, the calls to run take it into account (`tt()`, `strata()`, `anc = `); before, the call was the model whose
  assumption had just been rejected. Corrected: interval-censored times with a left limit of 0 stopped with a message about `times`; `parsurv()` is the recommended regression model for interval-censored times; `cure()` was
  both an alternative and "not for this question" with a plateau; `cox()`, `csc()`, `fg()` and `rforest()` were recommended for a formula without covariates, which they refuse; the survival of the families was missing there.
- `assess()` with the data of a model takes about half the time for large data (choice of the columns for the test of the censoring).
- `weights()` of a fitted model returns the case weights; for tables and estimators it says that it is not defined (an internal error before).
- `assess(p, outcome = y)`: predicted probabilities of a binary outcome are evaluated without times and without censoring: Brier score and IPA, AUC with the variance and tests of DeLong, calibration (logistic
  models: smooth curve, ICI, slope and calibration in the large), decision curve, ROC curve and the values at cutoffs, with weights, clusters, bootstrap band and validation by refitting. Sources: vectors, `glm`, `lrm`,
  `rpart`, `randomForest`, `ranger`, `caret` and any class with `predict = `.
- `assess()`: the test whether censoring depends on the columns of `data` was left out without a word when two columns were collinear; it now uses the linearly independent ones.
- **Numerical change** decision curves and the values at cutoffs: a predicted risk that equals a threshold up to rounding is at the threshold. The default grid `seq(0, 0.5, 0.01)` holds 0.35, 0.41 and 0.47 with a rounding error, so that
  risks rounded to two decimals were left out there (`decision_curve()`, `assess()`, `compare_models()`, `roc_curve(cutoff = )`); predictions with all their digits do not change.
- Evaluators on every model of the package and on models of other packages (`validation/evaluators`): `compare_models()`, `model_scan()` and `decision_curve()` read a model that is not of this package as `assess()` does
  (registered class, `riskRegression::predictRisk()`, or a method `predict(object, newdata, times, cause)` of its class); before, `coxph`, `CauseSpecificCox`, `rfsrc`, `ranger` and others were left out of a comparison.
  `assess()` takes a class written by the user with such a method, `coxph()` without `x = TRUE` (when its data are still there unchanged) and `flexsurvreg()` called with the name of a formula.
- A prediction without a time is no longer scored in silence: `glm` at one time with a warning, at several times an error; `nnet`, `lm` and other classes whose `predict()` has no `times` are refused by `compare_models()`.
- `assess()` and `compare_models()` name three mistakes that gave wrong numbers without a word: survival probabilities given as risks, a status coded 1 = censored and 2 = event, and a model of one type of event on an
  outcome with competing events.
- **Numerical change** `roc_curve(definition = "incident")` of a `csc()` model with `offset()` counted the offset twice.
- `pseudo_glm(type = "survival")`: with competing events it is refused where the risk of a cause is evaluated (its complement is the risk of any event); with one type of event `cindex()`, `decision_curve()` and
  `compare_models()` accept it as `assess()` does.
- The risk after a landmark of `fg()` with `strata()`, or with `weights = data$w` inside a function, could not be computed.
- `assess()` with `time` and `status` leaves out subjects with missing covariates, as with the outcome of the model; `data` that is not a data frame, a transposed matrix and a model function with one argument are named.
- **Numerical change** (review of the computational core): `fg(censoring = )` and the models that share its weights gave a wrong standard error when one subject dominated the censoring model (an outlying
  covariate: 1e90 in place of 0.24) or when a stratum had no event of the cause; both now equal the numerical jackknife. Without censored subjects every weight is 1 (an internal error before).
- **Numerical change** a row with weight 0 is a removed row in `cox()` (it could enter the ties of the Efron method and stop the fit when it held the last event), `ph_test()`, the calibration groups and the event
  counts of `assess()` and `roc_curve()`.
- **Numerical change** standard errors and intervals of predictions of `parsurv()`, `cure()` and parametric `csc()` do not depend on the origin and the unit of the covariates and of time: the step of the numerical
  derivative is relative to the parameter (changes of about 1e-7 for ordinary data, large for a covariate far from 0, where the interval of a cured fraction was 0 to 1).
- **Numerical change** weighted Kaplan-Meier and Aalen-Johansen estimates, censoring weights and concordance: the weight at risk is summed from the end and not reduced step by step, so that the survival after the
  last event is exactly 0.
- **Numerical change** `adaptive_inference()` with Fisher's product test: the exact confidence bound could be far too small (-1.75 in place of 0.03) or missing when the second stage was much stronger than the first.
  Spending functions, first-stage exit probabilities and adaptive levels keep the relative accuracy of very small probabilities, and no probability is given to analyses after an empty continuation region.
- **Numerical change** `cox()` with delayed entry: when a subject with a very large risk score (an offset or an outlying covariate) entered late, the risk sums of the earlier event times lost all their digits
  (coefficient 4e-12 in place of 0.019); they are formed anew where that happens.
- **Numerical change** `km()`: the median (and its limits) of a curve that reaches exactly 0.5 was sometimes the next event time, because 0.5 was stored with a rounding error; also the median of `turnbull()`.
- **Numerical change** `logrank_test()`, `gray_test()`: a group that is never at risk together with another group at an event time is left out with its degree of freedom, as in `survival::survdiff`; the statistic was missing before.
- **Numerical change** gamma frailty with case weights that are not whole numbers: the likelihood and its derivatives lost their digits for a small frailty variance (errors of up to 2e+02 in a second derivative, now 1e-14).
- **Numerical change** `roc_reg()` with the direct regression and the logistic link: the area under the curve is exact to rounding (errors of up to 7e-5 before).
- **Numerical change** case weights with a small sum (for example weights that add to 1): `parsurv()` could stop at its starting values, the treatment model of `adjusted_risk()` was held back by its ridge, the standardised
  differences of its balance table were missing, and E50 and E90 of `assess()` were the smallest error. Other results change only beyond the accuracy of the iteration.
- Faster `cox()` with `frailty()` and many events per cluster (16000 subjects in 50 clusters: 6.1 s to 0.13 s), the same estimates.
- Faster robust standard errors for many subjects and covariates (the sums of products of the scores 2 to 18 times faster, equal in every bit).
- **Numerical change** `rforest()`: a cut between two neighbouring floating-point numbers separates them.
- The print of a model whose search ended with a diverging estimate begins the reason with a note that the estimate, its standard error and its test should not be used.
- Faster: predictions of parametric `csc()` models with proportional hazards for many subjects (`adjusted_risk()`: about 10 times or more), `roc_curve(estimator = "local")` (about twice).
- `fg(censoring = )` names the censoring (or entry) model when it cannot be estimated, instead of an internal error code.
- An error in a parallel computation (no memory) is reported and no longer ends the session.
- `adjusted_risk(estimand = )`: the target population can be all subjects (`"ATE"`, as before), the treated (`"ATT"`, with `focal`), the controls (`"ATC"`), or the subjects given by overlap or matching weights, for the
  g-formula, the weighted and the augmented estimator, with two to ten treatment values. `weights(x)` and `as.data.frame(x, what = "weights")` give the weights for other models, `plot(x, which = "propensity")`
  and `plot(x, which = "balance")` (also `autoplot()`) the mirrored propensity scores and the balance of the covariates. The help shows how weights and matched sets of the package MatchIt go into a model.
- **Numerical change** `adjusted_risk(method = "ipw", B = 0)` has intervals: the standard errors of the influence function, with the estimation of the treatment model, clusters, delayed entry and case weights.
  The standard errors of `method = "aiptw"` with `B = 0` take the clusters of the outcome model into account; estimates are unchanged.

- `sim_surv()`: `offset()` inside a formula of a cause, of a censoring model or of a covariate was left out without a message; it is now refused with the element to use instead (`offset = ~ ...`),
  and a dot in these formulas is refused with a clear message. `cens_dependent()` checks `coef` and `baseline` at once and accepts all parameters as `theta`; `sim_trial()` checks `count` and `treatment`;
  `sim_fixed()` refuses infinite numbers and matrices. Covariates named `time` or `status` gave two columns of one name and are refused; a text column of `truth_at` with one value stopped with an
  internal error. With a hazard function h(t, x) the data begin with `time` and `status`, as for the other causes.
- `sim_surv()` with time-varying effects (`tt`) draws the data 8 to 9 times as fast: the baseline values are shared by the subjects (the times agree to about 1e-12).
- **Numerical change** quantiles of the normal distribution are found by algorithm AS 241 (Wichura 1988), as in R itself: two to three times as fast and accurate to 6e-16 also in the upper tail. Results that use
  them change in the last digits. Event times from a piecewise exponential baseline, a table, a Cox model or a hazard function of time are found in the piece that holds them instead of by search (100 times as fast with
  800 pieces; differences of about 1e-14).
- **Numerical change** `rforest()` and `causal_forest()`: of cut points that divide a node equally well the first is kept; the last bit of the criterion, which depends on the computer, decided before. A tree can
  change only where two cut points are equally good.
- `sim_study()` refuses an empty `truth_at` and infinite `times`, `sim_surv()` a `cor` outside (-1, 1), and `simulate()` of a weighted `directcif()` model names the reason. The figure of a study with one scenario has
  no axis title without values.

- **Numerical change** `power_surv(design = )` and `sample_size_surv(design = )`: an argument that is not given is that of the design; with `survival` given, `accrual`, `loss` and `integration` of the design
  were replaced by 0 and "exact". The final stage-wise inference of `gs_monitor()`, `gs_rci()` and `adaptive_inference()` is found about six times as fast, group-sequential boundaries three to four times (the limits differ by less than 3e-10), and the search for the
  information of a design no longer fails for large risks.
- Study design functions refuse what they ignored or answered with an internal error: a power at or below `alpha / sides`, unknown or unnamed arguments and several values with
  `power_surv(design = )`, `nsim`, `intervals`, `phi_size` and `phi_reps` outside their range in every call, arguments of another `type` or `procedure` in `gs_derived()`, data of the other kind of design and lengths
  that do not fit in `adaptive_inference()`, and in `adaptive_design(k > 2)` an argument of the other test. Weights of `adaptive_design()` whose squares sum to 1 only up to rounding are accepted.
- `plot(what = "cef")` of `adaptive_design()` without a futility rule stopped with an internal error; the futility level is drawn where the design has one. The figure of the predictive power has its own title.
  The prints of `gs_design()`, `adaptive_design()` and `adaptive_analysis()` name the source of the method, and `cond_power()` and `curtail_bounds()` return the attribute `events_final`.

- **Numerical change** `causal_forest()`: a row that every tree holds in its sample has no out-of-bag effect; its standard error was given as 0 and is now missing.
- **Numerical change** forests with delayed entry (`rforest(Event(time, status, entry = ) ~ ...)`): `adjusted_risk(method = "ipw")` ignored the entry times; `cindex()` and `predictive_bound()` ignored
  them too and are now refused with the reason, as for the other models.
- **Numerical change** `rforest(sample = "bootstrap")` draws as many rows as the data have, the bootstrap sample of Breiman (2001). It drew 0.632 of them with replacement; `sample_fraction = 0.632` gives the old forest.
  `sample_fraction` is `NULL` by default: 0.632 without replacement (unchanged), 1 with replacement.
- **Numerical change** the threshold of `min_depth()` counts the nodes that are split, not the terminal ones (Ishwaran et al. 2010, p. 208, eq. 3). It was too small, so covariates near the threshold could be left out;
  the depths are unchanged. Checked by simulation of the null distribution and against comprisk.
- **Numerical change** forests do not depend on the unit of the data any more. An outcome with a variance below 1e-12, `cause_weights` below 1e-6 and a treatment with a very small spread
  left trees without splits; an outcome or covariate that is constant up to rounding was scaled as if it varied. The thresholds are now relative to the size of the values.
- `rforest()` for survival and competing risks is faster with many rows (10 trees, 30000 rows: 1.7 s instead of 7.7 s): the out-of-bag concordance is found in n log n steps instead of n^2, and the event times of a node from ranks.
  The statistic of a split is the same up to rounding, so a tree can change only where two splits are equally good.
- **Numerical change** `rforest(splitmethod = "extratrees")` for one number or two classes draws its cut points without sorting (two to three times as fast); the cut points for a given seed differ, their law does not.
- **Numerical change** `cindex()` of a forest without `newdata` uses the out-of-bag risks; the risks of trees that had seen the subjects gave a value that was much too high.
- `assess()`, `roc_curve()` and `cindex()` of a regression, classification or pseudo-value forest stop with the reason. A forest fitted with a dot keeps its formula written out.
- `causal_forest(propensity = )` is one probability or one for each row, above 0 and below 1; another length was recycled. `importance()` of a causal forest refuses `groups`, `condition` and `measure`,
  `forest_tree()` and `representative_tree()` refuse `times` for numbers and classes, where these had no effect.
- Figures of forests: `colors` also sets the colours of heat maps and of the figures of one series; the error figure names the splitting rule; the proximity figure of a
  forest without out-of-bag predictions is refused with the reason; the terminal nodes of a regression or classification tree are coloured completely, and cells without a value are empty in the print of a tree.

- **Numerical change** `importance()` of `rforest(cause_weights = )`: the forests grown again for `type = "holdout"` and for standard errors used equal weights of the causes; they now use those of the
  forest.

- **Numerical change** `model_guide()`: the verdict on proportional hazards uses the p-values adjusted by the method of Holm over all covariates and models (new column `p_holm` of the table
  "checks"); with many covariates one small p-value no longer turns the advice. AIC and BIC of the family step count the variance of `frailty()` as a parameter. The typical subject has the first level
  of a text covariate, as in the model matrix, whatever the first row of the data holds, and `FALSE` for a logical covariate.
- `model_guide()`: a horizon beyond the follow-up is an extrapolation in the table of models too, whatever the `goal`: `cox()` is then "not for this question", as the route said, and the call given for
  `csc()` has a parametric baseline. `rmst()`, `landmark()`, `causal_forest()` and `turnbull()` are "not for this data" where the formula has a feature that they do not accept.
- `model_guide()`: a dot in the formula, a factor as status, named arguments of `Event()` and a call made by `do.call()` stopped the family step or gave calls that could not be run; warnings of
  `compare_models()` are kept as notes; `folds = 1` is refused.

- `term_value()`: a Cox, cause-specific Cox or Fine-Gray model with one covariate gave an empty row for it. The model without the covariate now has the likelihood at beta = 0 and is scored as the
  Kaplan-Meier or Aalen-Johansen estimate, so the test, the AIC and the measures of prediction are given.
- **Numerical change** `term_value(B = )`: for `cluster()` or `frailty()` of an expression, or added by a change, the bootstrap drew subjects; it now draws whole clusters. `B` is 0 or at least 20.
- `term_value()` refuses data that were changed after the fit, elements of `add` that remove terms, add the outcome or are in the model already, and names the reason; data of a fit made inside a function
  are found; case weights may stand beside missing covariates; one set of `times` serves all models of a list; warnings of `compare_models()` are kept as notes; `rng = "core"` also holds for the folds.
- Models fitted with a dot (`~ .`) keep the formula written out, so that `update()` and `term_value()` change its terms. `print(x, change = )` of `term_value()` refuses positions that do not exist.

- `separable_effects()`: the bootstrap is 1.5 to 3.6 times faster (200 samples of 1000 subjects with three estimators: about 0.6 s). It runs in one call of the core for 25 samples, and every model starts from
  its estimate in the data; the intervals agree with the earlier ones to about 2e-10.
- **Numerical change** `separable_effects()`: `offset()` in `time_terms` or `censoring` was left out without a message; it is refused, as are `strata()`, `cluster()`, `frailty()` and `tt()` in every formula.
- **Numerical change** `separable_effects(method = "ipw_y")`: an arm without an event of interest gave risks of 0; it is refused with the reason. An arm without an event of one kind gives a warning.
- **Numerical change** `separable_effects()`: times that agree with an end point of `breaks` up to rounding (0.3 and 3 * 0.1) belong to it, as in the other functions (relative tolerance 1.5e-8).
- `separable_effects()`: a treatment given as text stopped with an internal error, and a factor could not enter an interaction with `k`; `.` in the formulas, `time_terms = ~ 1` and `times` on a decimal grid work;
  too few intervals, weights that are all 0 and the treatment as a covariate of its own model have clear messages.
- The figures of `separable_effects()` show the pointwise bootstrap intervals (`interval = FALSE` leaves them out) and one scale for all panels. An unknown `method` in `plot()` and `autoplot()` of the
  results of `separable_effects()` and `adjusted_risk()` is named.
- **Numerical change** `adjusted_risk()`, methods `"ipw"`, `"both"`, `"aiptw"` and `"all"`, and the treatment model of `separable_effects()`: a covariate in very small or very large units, or far from 0
  (for example values around 1e6, or below 1e-6), was held back or lost in rounding in the model of the treatment, without a sign, and the weights did not adjust for it. The columns are now brought to a
  common scale and origin before the fit, so that units have no effect; for covariates in usual units the results are the same. The model of the treatment is also about 4 times faster.
- **Numerical change** `adjusted_risk(method = "aiptw")` for the result of `time_effects()`: the constant effects of the original model were used; it is now the model with its time-varying effects.
- **Numerical change** `adjusted_risk()` for `fg(... + frailty(id))`: weighting always estimated the incidence of cause 1 and ignored the other causes. It is now the cause of the model, as in the
  title and the standardisation.
- **Numerical change** `adjusted_risk(method = "aiptw")`: where the survival of a subject falls to 0, a rounding residue of about 1e-17 could become a divisor (late times of some bootstrap samples).
- `adjusted_risk()` warns when the covariates of the treatment model separate the treatment values completely; variables of `ps_formula` and `censoring` that are missing or have missing values are named;
  `strata()` in these formulas no longer needs the package 'survival'; the treatment is refused as a covariate of its own model. The panels of the figure have one scale.
- Models with `frailty()` keep the outcome with all causes and their case weights. **Numerical change** `cindex()` of an `fg()` model with `frailty()` without `newdata`: subjects with a competing event were
  taken as censored.

- `time_effects()` is much faster: the data are no longer split at every event time (four forms for two covariates: 1000 subjects 2.0 s to 0.03 s, 3000 subjects 23 s to 0.25 s), and the result
  no longer holds the split data. The estimates are the same. The forms now change at every event time up to `max_rows = 5e7` subjects at risk summed over the event times (5e6 before), beyond it
  at up to 3200 quantiles, and steps are always exact (**numerical change** for data of more than about 3000 subjects). With delayed entry a flexible form of a factor could fail to converge where a
  finite maximum exists; it now gives the fit of `survival::coxph()`.
- **Numerical change** `time_effects(bootstrap = )`: samples in which no effect was flagged were left out by an internal error, so the selection frequencies of the time-varying forms were too high and
  the frequency of "constant" too low. They now count with constant effects.
- **Numerical change** `ph_test()` and `time_effects()` with delayed entry and `transform = "km"`: when the only subject at risk at an early time has the event, the Kaplan-Meier estimate is 0 from then on
  and the test saw no later change without saying so. A warning (a note in `time_effects()`) now names the time and recommends `transform = "rank"`; a statistic that consisted of rounding errors is `NA`.
- `predict()` of the result of `time_effects()` for an `fg()` model of another cause than 1 refused its own cause, which also stopped `adjusted_risk()`.
- The figures of `time_effects()` draw step forms as steps, the axis covers the curve over the central 95% of the event times (a form in log(t) is unbounded near time 0), and `autoplot()` cuts every panel
  at its own range.
- **Numerical change** `roc_curve(landmark = )` with competing events and a model of the whole follow-up: the risk after the landmark was divided by the probability of being free of the cause of
  interest and not of every cause. It is now that of `assess(landmark = )`; `fg()` models are accepted there with the other causes fitted, as in `assess()`, and `time` and `status` may be left out.
- **Numerical change** `roc_power(index = "sensitivity")` was wrong: the normal quantile was taken twice, so the variance did not belong to the difference. `auc` and `null` are now sensitivities
  between 0 and 1, compared on the normal quantile scale (Obuchowski and McClish 1997).
- **Numerical change** `roc_curve(cutoff = )`: points of the curve whose criterion differs by rounding only are ties, and the highest threshold is taken; a target such as `sens = 0.7` that is met exactly
  is no longer missed by rounding.
- `predictive_bound()` with a formula: `~ .` took the event type as a covariate of the models of any event and of the censoring (numerical change), and an outcome written
  as an expression stopped with an internal error for `model = "fg"`. Calibration on the data of the fit gives a warning. A mean of the estimating function within 1e-12 of 0
  counts as 0 (numerical change where rounding decided). Faster with many calibration subjects.
  With one event type it stopped when a predicted incidence reached 1; it now goes on, as with several causes.
- `roc_reg()` refused covariates with large values (a date, a year, a code) as collinear, or gave missing curves with `approach = "survival"`. The units and the origin of a covariate have no effect
  on the result any more.
- `roc_curve()` and `roc_multiclass()` are faster with many subjects (50,000: 1.5 to 2.5 times), and `roc_multiclass()` orders every column once for all pairs of classes.
- `roc_curve(definition = "cumulative")`: models with delayed entry are refused, as in `assess()`, unless `landmark` is given (the entry times were left out without a message). The number of subjects left
  out for a missing value in a variable of the models is given in a note.
- `roc_curve(validation = )` refits a model of this package from its stored call when `fit` is not given, as `assess()` does.
- `roc_curve(definition = "static")` is 3 to 4 times faster, its bootstrap and that of `definition = "incident"` about 5 times (AUC(t) at every event time is no longer computed in the
  bootstrap samples, where it is not used); `roc_reg(approach = "direct")` is faster too. The values are the same.
- `roc_curve(landmark = )` with a time beyond the follow-up had lost its note on the landmark. A `tau` before the first event time is explained in a note (the concordance index is missing).
- `plot()` of a sample size, power or group-sequential design no longer prints the object as well.
- `roc_compare()` warns when two time-dependent analyses seem to be of the same subjects, which it takes as independent samples. `confint()` of ROC results names an unknown `parm`.
- `landmark()`: `~ .` with `model = "fg"`, `"csc"` or `"binom"` took the columns of the stacked data, the outcome among them, as covariates; it now stands for the columns of `data`. With
  `model = "binom"`, a formula without covariates and `landmark_effect`, the terms in `s` were left out without a message. `landmark_effect` can be used together with `strata()`. Columns of
  `data` named like those of the stacked data (`.lm_time`, ...) are refused.
- `landmark()`: `plot(which = )` with several landmarks such as 1 and 10 stopped with an internal error; two landmarks that differ only after the seventh digit were taken as one and the
  estimates of the next landmark got the wrong label. The columns of `predict()` for `model = "csc"` are named by the times since the landmark.
- `update()` of a landmark supermodel changes the formula as it was given (it stopped before); `summary()` of a supermodel begins with the landmarks,
  the window, the subjects and the landmark effect as `print()` does, both take `level`, and `methods_used()` records the arguments of `landmark()`
  instead of the names of the stacked data.
- `assess()`: evaluation on data in which a covariate is constant or a factor has one level (one centre, one sex) no longer stops; with several models the subjects with a missing value in a
  variable of any of them are left out for all, with a note (it stopped). Sources without a name are called `FineGrayFit` and not `SurvX::FineGrayFit`.
- `assess(check_censoring = TRUE)`: columns that repeat the status under another coding, or that number the subjects, are no longer tested or proposed for the censoring model.
  `censoring = ~ .` is refused, since it takes the outcome into that model. `calibration_band` between 1 and 19 is refused by name. `time` of `plot()` must be one time.
- `km()`, `aj()`, `landmark()`, `rmtl()`, `hazard_np()`, `dist_plot()`: `strata()`, `cluster()`, `frailty()` and `tt()` in the formula are refused with a message; the answer depended on
  whether the package survival was attached.
- **Numerical change** `assess()`, `compare_models()`, `model_scan()` with `measures = "d"`: R2_D was too large. It is V/(V + pi^2/6) with V = pi D^2/8, the variation of the prognostic index
  (Collett 2015, sec. 3.12.1), and the factor pi/8 was missing. D itself is unchanged; both now equal `survival::royston()`.
- **Numerical change** `roc_curve()` and `assess()`: at the two ends of a weighted ROC curve rounding left a specificity of -1e-17 instead of 0; predictive values, and the limits of their
  bootstrap intervals, could lie outside 0 to 1. The ends are now exact and a predictive value is missing where nobody is on its side of the cutoff.
- **Numerical change** `assess(validation = "bootstrap")`: every value is corrected by the replicates in which it is defined, and is missing when fewer than half are; one undefined predictive
  value made every corrected value of the source missing. Values are also kept when a `score` is given for some of the sources only.
- **Numerical change** `assess(calibration_band = , rng = "core")`: the band used the generator of R with that seed; it now uses the generator that was asked for.
- `assess()`: 3 to 4 times faster with several models, times and measures: the censoring weights, the null model and the orders of the times and risks are found once.
- `plot()` and `autoplot()` of `assess()`: the Brier score at a single time shows the line of the model without covariates; the note of a `ggplot2` figure is no longer cut.
- **Numerical change** `compare_models()`, `assess()`, `model_scan()`: two models with the same predictions (a Cox and a Fine-Gray model with one event type) differ by rounding only, and the paired
  test of that rounding gave a p-value, for example 0.04. A difference and a standard error of at most 1e-10 are now 0, without a p-value, and are printed as `the same`; the first of
  such models stays the best one.
- **Numerical change** `model_scan()` with `frailty()` and `offset()`: the models with the clusters ignored had lost the offset.
- `compare_models()`, `model_scan()`: `~ .` leaves out rows with a missing value in any column (it stopped with an internal error); a term without a value in some rows, a fractional `cause`,
  `groups` below 2, models with the same name, a `horizon` before the first event, more folds than subjects and invalid `top` are refused by name; a time or horizon beyond the last observed time
  gives a warning. `models` of `model_scan()` takes `sx_model()` objects without a name.
- `model_guide()`: the call it writes for `hazard_np()` has the groups only, as for `km()` and `aj()`; with `cluster()`, `strata()` or `frailty()` in the formula the call was refused.
- `summary()` of `model_scan()` names only the measures that were computed. `report()` writes names with `<`, `>` or `&` correctly and names a folder that does not exist.
- `plot()` and `autoplot()` of `compare_models()` and `model_scan()`: the best model is also marked by its symbol (diamond; filled and open circles in the ranking), a note explains the symbols and
  bars, and long names are shortened in the middle so that they stay different.
- **Numerical change** `fg()`, `fg_path()`, `ph_test()` and the predictions with delayed entry: the fit no longer expands the data to one row per subject and event time. The time grows with
  n log(n) and not with the square of n (8000 subjects: 1.9 s to 0.02 s; `fg_path()` with 1500 subjects: 24 s to 0.3 s). Ordinary data give the same estimates (relative difference about
  1e-12). Where a subject with a very large risk (a large `offset()`) leaves the risk set, the later sums had lost their digits: such fits were wrong or did not converge and are now exact.
  The residuals of `ph_test()` for tied events come in the order of the data.
- `assess()`: `cluster()`, `frailty()`, `tt()` and `offset()` in the formula of `censoring` are refused by name: an offset was left out silently, and a cluster became a covariate when the package
  survival was attached. Invalid `cutoffs`, `B` and `"d"` with competing events, weights or clusters stop before anything is computed. The rows that the model itself left out are counted in the note.
- `plot()` and `autoplot()` of `assess()`: the ROC curve joins its points by straight lines, as `roc_curve()` does, so that the area under it is the AUC; with tied risks (a score with few values) it was
  drawn as steps below the curve. `points` and `smooth` switch the risk groups and the smooth curve off; the caption explains only what is drawn, in the same words in both.
- `landmark()`: further arguments with `model = "aj"` stop with the names of the models they belong to; a `cause` that is no whole number is refused there and in `predict()`, `.` leaves out the columns of
  `id` and `rtime`, and `sx_references()` of a supermodel names the sources of its landmark method. `cif_coherent()` refuses landmark supermodels.
- `decision_curve()`: two sources with the same name are refused; the print and the figure showed the numbers of the first for both. The rows of `data` with a missing value in a variable of
  any of the models are left out for every source (a list of a model and numeric risks stopped with a misleading message). Thresholds are put in increasing order, repeated ones are used once.
  Data with delayed entry stop with a message that names what to use instead.
- `cindex()`: subjects with a missing or infinite score, time or status are refused (they were left out without a message); `time` and `status` together with a fitted model are refused
  (they were ignored); weights and clusters follow when rows of `newdata` with missing values are left out. New methods `summary()`, `as.data.frame()` and `nobs()`.
- `cindex()`, `decision_curve()`, `brier_score()`, `auc_t()`, `calibration()`: negative times, fractional, negative or text status codes and `cause = 1.5` are refused (some were cut to whole
  numbers, or a factor was read as its codes).
- `cindex()` and `decision_curve()` with a fitted model and new data in which a covariate is constant or a factor has one level (validation in one centre, or in one sex) no longer stop with a
  message about collinear covariates: only predictions are needed. Rows with a missing stratum are left out like those with a missing covariate. Models of interval-censored times are refused by
  name. `cindex()` of `cifreg_binom()` and `pseudo_glm()` fits at one time uses that time by default (it stopped).
- `cindex()` without a comparable pair: the influences `dfbeta` are missing like the index itself (they were 0).
- `decision_curve()` is 5 to 8 times faster (the subjects are ordered once for all thresholds) and `cindex()` about a third faster, with the same values.
- `plot()` and `autoplot()` of `risk_input()` draw every time (only the first four were drawn, without a message).
- `risk_input()`: `label` must be text. `assess_register()`: a prediction function without arguments is refused.
- `coef()`, `residuals()` and `nobs()` of test results, tables of a forest and decision curves stop with a message that says what to use (`coef()` returned `NULL`).
- numerical change: `cum_resid_test(type = "time")` uses the efficient score of the coefficients (ADR-040): the part explained by the baseline parameters is removed. The plain score
  used before changed when a constant was added to a covariate (p = 0.488 and 0.005 for z and z + 1000 on one data set). Size and power by simulation: see the help.
- numerical change: `cum_resid_test()` is 2 to 11 times faster (n = 3000, 1000 realisations, omnibus process: 2.8 s instead of 31 s for a joint fit). With at most 1/2 n points the
  realisations are drawn from the triangular factor of their covariance: same distribution, other draws, so p-values change within the simulation error. The observed processes change by rounding only.
- `cum_resid_test()`: a fit without covariates is refused with a message; `term` and `cause` of `plot()` are checked; the figure of `type = "link"` and `"omnibus"` says what is drawn.
- numerical change: `ph_test()`, `link_test()` and `cum_resid_test()` with a covariate far from 0 or on an extreme scale: the covariates are centred and
  scaled for the computation, so that the tests do not depend on the origin or the unit. Other data change by rounding only.
- `ph_test()`: the cost grows as n log n (it grew as n^2 with strata or delayed entry). A fit that did not converge is refused; a covariate that separates events gives a warning; a
  cause whose events are all at one time is refused, or left out of a `csc()` fit with a warning; `var`, `cause`, `df` and `level` of `plot()` are checked; the figure of a Fine-Gray
  model speaks of Schoenfeld-type residuals and subdistribution hazards.
- numerical change: `pseudo_glm()` with a covariate far from 0, on a very large or small scale, or nearly collinear with another one: the covariates are centred and scaled for the
  computation, also for `variance = "corrected"`. Before, a covariate times 1e8 or 1e-8, or with mean 1e6 standard deviations, stopped with "no valid fit was reached". Other data change by rounding only.
- `pseudo_glm()` with the log, complementary log-log or logit link converges also with few events or an extreme covariate value (it stopped at `max_iter` close to the solution with a
  warning): near the solution the steps use the exact derivative of the estimating equation. The solution of other data is the same.
- numerical change: `fg_path()` is 7 to 10 times faster without delayed entry and censoring model (4000 subjects, 20 columns, 50 values of lambda: 21 ms instead of 157 ms; the gain grows
  with the number of columns), and SCAD and MCP converge in cases with more columns than events where they stopped at `max_iter`. The solutions satisfy the same conditions with the same tolerance (differences below 1e-6 on standardised columns).
- `pseudo_glm()`: the exact pseudo-observations cost O(n) per time instead of O(n^2) (5000 subjects, three times: 0.7 ms instead of 87 ms); the values differ by rounding only.
- `pseudo_glm()` without an event up to the largest time stops with a message (the identity link gave effects of 0 with standard errors of 0); `cause` and `max_iter` must be whole numbers, 1 or larger.
- `pseudo_glm()` without covariates: `print()` with the identity link stopped with an internal error; it and `cifreg_binom()` now say that there are no covariates.
- `cif_coherent()`: `gamma` outside (0, 1) is refused also when no intervals are computed.
- `autoplot()` of the fits and designs checks its arguments as `plot()` does: a colour, line type or line width that is none is refused by name (ggplot2 left the curve out with a
  warning or stopped with an error of its own).
- `plot()` and `autoplot()` of `fg_path()`: new arguments `col`, `lty`, `lwd`.
- Base figures: the names of the curves of `plot()` of `fg_path()` stand beside the curves and never cover each other; the caption of `plot()` of `cif_coherent()` stands above the legend, as in the other figures.
- numerical change: `cifreg_binom()` with a covariate far from 0 (mean above 16 standard deviations) or with nearly collinear covariates: the covariates are centred or fitted in
  orthogonal coordinates, as in `cox()`. Before, a covariate with mean 1e6 and standard deviation 1 stopped the fit at coefficients of 0. Other data change by rounding only.
- `cifreg_binom()` takes about 40% less time for large data (50000 subjects: 0.05 s).
- `cifreg_binom()`: when no event of the cause is seen by `time` the message names both; `cause` and `max_iter` must be whole numbers, 1 or larger (`cause = 1.5` was taken as 1).
- `plot()` and `autoplot()` of `cifreg_binom()` and `pseudo_glm()`: the effects of categorical covariates are named as in the print ("g: b vs a"); long names are broken into lines in base
  graphics (they took the space of the figure); an estimate without an interval is inside the axis; new argument `lty`.
- numerical change: `dist_plot()` of a fitted model ties Cox-Snell residuals that differ by rounding error only (rule of ADR-039). An event and a censored subject with the same
  residual were ordered by the rounding, which changed the curve by about 1e-4 (n = 120).
- `dist_plot()`: data without events, a cause that does not occur, a continuous variable on the right-hand side, `cause` of a model with one event type and `data` with a fitted model are
  refused with a message (some stopped with an internal error, others were ignored); a group with events at fewer than two times is left out with a warning (it was left out without one). The
  axes of the exponential panel start at 0, because the line of that distribution goes through the origin.
- Residuals of `cox()` and `csc()` are about twice as fast for large data; the results are the same to the last bit.
- `cif_data()`, `cif_plot()`: a Fine-Gray model with delayed entry, weights, strata, offsets, clusters or censoring options gives the curves of all causes (only its own cause was
  returned); a cause whose model cannot be fitted is left out with a warning that says why; `conf.int = FALSE` is honoured for `aj()`; a stratum without events has incidence 0;
  unordered `times` no longer stop with an internal error; the random numbers of the session are used only when there is a bootstrap. Refused with a message now: models with the same
  name or with different event types, `newdata` for `aj()` estimates alone, missing values in `newdata`.
- `cif_plot()` and `plot()` of the competing-risks models: the values written at `mark.times` are computed at these times. They were read from the grid of the drawn curve, so that a
  value of a parametric model, or of data with more than 600 event times, could be too small by up to about 0.005. The ggplot2 figure draws them too (they were ignored).
- `cif_plot()`: the subtitle states the level of the intervals, and the simultaneous band also for a list of models; a stacked figure of some of the causes calls the rest "no event of
  these causes" (before: "no event yet"); the note about incidences that add up to more than 1 is readable on the coloured area.
- Every curve of a figure has a line type of its own besides its colour, in base graphics and ggplot2, so that the curves differ in print without colour: `cif_plot()`, `plot()` and
  `autoplot()` of `km()`, `cox()`, `turnbull()`, `hazard_np()`, `rmtl()`, `adjusted_risk()`, `separable_effects()`, `cure()`, `decision_curve()` and `assess()` (sources also by symbol),
  `hazard_plot()`, `dist_plot()`, and the coefficient paths of `fg_path()`. New argument `lty` where it was missing; `lty = 1` gives solid lines as before. A simultaneous band is
  dotted now (it was dashed). A value of `lty` that is no line type is refused.
- `cif_plot(layout = "overlay")` with ggplot2 has a legend of the causes and one colour for each when there is one curve; `lty` was ignored by the ggplot2 figure. `col` gives the
  colours of the causes for that layout and for `"stacked"` (it was ignored). The subtitle of base figures with several panels is no longer cut at the upper edge.
- `plot()` and `autoplot()` with `newdata`: a row with a missing covariate is refused for every model; it was drawn as an empty curve or stopped with an internal error.
- numerical change: predictions, curves and residuals of `cox()`, `csc()` and `fg()` no longer depend on the origin of a covariate. With a linear predictor beyond about 700 at the
  values of the data (a calendar year with a large coefficient, an identification number) `predict()` gave `NaN` or, for `csc()` with strata or delayed entry, a wrong incidence without a
  message. Ordinary data change by rounding only (relative difference below 1e-11). Models with `frailty()` terms stop with a message in that case.
- numerical change: covariates of the censoring and entry models (`censoring =`, `truncation =`) that lie far from 0 are centred during the fit; before, `fg()` did not converge and
  the weighted `directcif()` gave other estimates (mean of 10000 standard deviations or more).
- numerical change: `time_effects()` with a covariate far from 0 (mean above 16 standard deviations): the covariate is centred before the refits; before, the time-varying effects
  and the predictions were wrong without a message. Other covariates give the same results as before.
- `csc()`: a row of `newdata` far outside the data has the limit of its incidence, with the warning that the row is not reliable; it was `NaN`. Curves of many rows and their average are
  about 6 times faster.
- numerical change: `cure()` no longer depends on the unit of time with a Gompertz latency, and covariates of either part that lie far from 0 or are nearly collinear are
  centred or fitted in orthogonal coordinates, as in `parsurv()`; before, such fits stopped without convergence. Other fits are unchanged.
- numerical change: hazards at the ends of the time axis are limits: `predict(type = "hazard")` of `cure()` at time 0 (it was 0 for an exponential or Gompertz latency) and at `Inf`
  (it was `NaN`), and that of `parsurv()` with a generalised gamma distribution at time 0 (it was always 0).
- `cure()`: `predict()` with `ns()`, `bs()`, `poly()` or `scale()` in the formula of the cured fraction uses the basis of the fit; it was computed again from `newdata`, so the
  predictions were wrong. Rows with a missing covariate of the cured fraction are removed, as the help page says. The print names a parameter that is diverging, as for `parsurv()`.
- `cure()` with covariates takes about half to a seventh of the time in samples of 500 to 50000 subjects (50000 subjects: 0.3 s in place of 1.6 to 2 s), with the same maxima.
- `parsurv()`, `csc()` and `cure()` with a generalised gamma distribution take about a third to a tenth of the time from about 500 subjects on, with the same estimates (relative
  difference below 1e-10): the integrals over the tails are shared by the subjects. The integral far out in the tail (log survival below -30) no longer loses accuracy, so a fit whose
  shape is diverging may end at a higher likelihood than before.
- `cure()`, refused with a message now: data in which every subject has the event, `.` in the formula of the cured fraction, `newdata` of another type or with infinite values in it,
  and `anova()` of models that are not nested (mixture against non-mixture, covariates of the cured fraction that the larger model lacks, other weights). `weights` longer than the data
  are refused by `parsurv()`, `cure()` and `directcif()`.
- `plot()` and `autoplot()` of `cure()`: new argument `cured` (`FALSE` omits the line of the cured fraction); the subtitle names a non-mixture model as such; `times` must be positive;
  `newdata`, `level` and other arguments without a meaning are refused.
- `directcif()`: a missing covariate in `newdata` gives a missing prediction. Before, the incidence was 1 with the standard error 0 (and the restricted mean time lost
  was the horizon itself), without a message.
- numerical change: `directcif()` with a covariate far from 0 (mean above 16 standard deviations, such as a calendar year) stopped before the maximum, sometimes reported as
  converged with a log-likelihood 3 to 15 units too low. With the baselines `"gompertz"`, `"gompertz3"`, `"weibull"` and `"spline"`, which absorb a shift of the covariates, such a
  covariate is centred during the fit (all three estimators) and the results are those of the centred covariate. The mixture baselines and `"logistic3"` depend on the origin of
  the covariates by their definition: a warning names the covariate. Fits without such covariates are unchanged.
- numerical change: `directcif()` with nearly, but not exactly, collinear covariates is fitted in orthogonal coordinates, as `cox()` and `fg()` are; before, such fits often stopped
  without convergence and without standard errors. `directcif(estimation = "constrained")` no longer depends on the unit of time (times above about 1e10: the fit stopped).
- `directcif()` is about 1.5 to 3.5 times faster, with the same results to the last digit.
- `directcif()`, refused with a precise message now: a gap in the causes of the data (joint estimator), events that all have the weight 0, a wrong number of values of `link` or
  `baseline` with the weighted and constrained estimators (the first ones were used), `link` as a data frame, unordered `knots` with the weighted estimator, several causes in `predict()`.
  `cause` is checked under `do.call()` too, in every function. `newdata` without rows is named by the parametric models and by `cif_data()`.
- `directcif()`: `anova()` accepts nested baselines (`"gompertz"` in `"gompertz3"`, `"weibull"` in `"spline"`) and refuses models with other baselines, knots or time
  distributions (`cond`), or without a parameter of the smaller model (`tvc`, `timing`, `shape`); before, such models were compared without a message.
- `cif_data()`, `cif_plot()`: the curve of another cause of a weighted `directcif()` fit is computed with the offset and the time-varying effects of that cause; those of the
  cause of the fit were used.
- `hazard_np()`: the choice of the bandwidth takes time in proportion to the number of events and no longer to its square (20000 subjects: 6 s before, 0.03 s now), with
  the same bandwidths and estimates. New: `summary(fit, times)`, `as.data.frame(fit, type)`; the print states whether the bandwidth was given and whether boundary kernels
  were used, and the cumulative hazard is drawn from time 0 as a step with a stepped band. Refused with a message now: `bw` with more than one value (the first one was used),
  `bw` above half of the last event time with boundary kernels (the estimate was far too small), data without events, a wrong `cause` in `autoplot()`.
- `hazard_plot()`: two models without names and with the same distribution were drawn as one, now each has its number in the legend; a list with only some names stopped with an
  internal error. Refused with a message now: models with different event types (a model of one event type was drawn as cause 2 of the others), `newdata` without rows or with missing
  values, fewer than two times. A warning names models that were fitted to other data than the non-parametric curve. That curve ends with the `times` of the figure.
  With several causes the texts and the legend of the base figure belong to the whole figure; the subtitle was written over the title of the first panel.
- `newdata` of every model: a variable that was a column of the data of the fit must be a column of `newdata`. When it was missing and the workspace had a variable of
  the same name, that variable was used, without a word when the lengths agreed, and the predictions were those of other subjects. Constants of a formula, such as `k` in
  `I(age - k)`, are read from the workspace as before. A variable or an offset from outside the data must have one value for every row of `newdata` (offsets were cut or
  recycled).
- numerical change: `Event(timefix = TRUE)` compares two times with each other (relative difference of at most 1.5e-8) and no longer with the mean time and an absolute limit.
  Rounding error is removed as before, in every unit of time. Distinct times are no longer tied when all times are very small (below about 1e-7) or one is about 1e8 times
  larger than the others; there `coxph()` of `survival` ties them, and agrees with `timefix = FALSE`. Data in ordinary units give the same results as before.
- The methods of a fit check their arguments as the functions do. Refused with a message now, accepted without one before: a `level` outside (0, 1) (`confint()` gave `NA`),
  a `cause` that is not a whole number in `predict()` and `plot()` (it was truncated), `labels` and `cause.names` that are not one text for each curve or cause, `newdata`
  with infinite values, `newdata` in the plot of the frailties, weights that are all zero in `cox()`, `tt` that is not a function. `confint(parm = )` names an unknown coefficient.
- numerical change: covariates that are nearly, but not exactly, collinear (one keeps less than a thousandth of its length after the others are taken out) are fitted
  in orthogonal coordinates by `cox()`, `csc()`, `fg()` and `parsurv()`, with `frailty()` too. Before, coefficients could be wrong or standard errors missing when the share
  was near 1e-6; now they agree with the same model written with well-separated covariates to about 1e-9. Exactly collinear covariates are refused as before.
- numerical change: a covariate whose mean is more than 16 standard deviations from 0 (a calendar year, an identification number) is centred during the fit. With a mean of 1e6
  standard deviations the results had 3 correct digits, with 1e8 the fit failed. Models with `frailty()` accept covariates on any scale.
- numerical change: `parsurv(baseline = "gompertz")` no longer depends on the unit of time (times in seconds or in centuries: the fit failed).
- numerical change: `parsurv()` with interval-censored times: an interval whose upper survival is 0 in double precision counts with its limit, the survival at the lower end.
  Before, it blocked the search, and Gompertz fits with wide intervals stopped before the maximum.
- `parsurv()` reports "a parameter is diverging or drifts on a flat likelihood", as `cox()` does, also for the shape parameters.
- Hazard ratios and limits of 1e7 or more are printed in scientific notation (before: with all their digits).
- numerical change: the automatic bandwidth of `calibration(smoother = "pseudo")` always counts the largest predicted risk. Before, a rounding error
  decided whether it was left out (as in `KernSmooth::dpik()`); with a largest value shared by several subjects the bandwidth could change by up to
  about 10% between computers. A given `bandwidth` that is a whole share of the subjects (0.29 with n = 100) holds that share exactly.
- numerical change: `power_surv()` and `sample_size_surv()` with `method = "simulation"` and allocations such as `ratio = 0.6` place the stated number of subjects
  in the experimental group; before, it could be one subject short (29 in place of 30 of 80).
- The rank of the critical value of the simulated bands of `aj()` and `rmtl_test()` no longer depends on rounding; nothing changes for the levels 0.8, 0.9, 0.95, 0.975, 0.98 and 0.99.
- numerical change: `predictive_bound()` with a formula meets the share given in `split`: a share that is not one over a whole number is
  taken from 20 folds (0.7 gives 70% of the data to the calibration; before, it gave 50%, and 0.3 gave 33%). Shares 0.5, 0.25, 0.2 are unchanged.
- `term_value()` prints Wald p-values below about 1e-16 instead of 0.
- `plot()` and `autoplot()` of `km()` draw every curve up to the last observed time of its group (before: up to its last event; a group without events had no
  curve) and mark the censored times (`censor.marks`; before, no mark was drawn). The numbers at risk under `cif_plot()` and `plot()` of `aj()` count
  only subjects who have entered when there is delayed entry (before: every subject from time 0). `as.data.frame()` of `km()` and `aj()` works when a
  group has no event (before: an error of R). The estimates are unchanged.
- `cif_data()`, `cif_plot()` and `plot()` of `aj()`: the default of `level` is now `NULL`, the level of the `aj()` estimate (before: 0.95 also for an estimate
  fitted with another level; other models keep 0.95). The curve of a group ends at the last observed time of the group (before: it ran on, flat, to the last time of
  all groups); `cif_data(times = )` still gives the values at every time asked for. The figure of an `aj()` estimate has a subtitle with the method and the intervals.
- `plot()` and `autoplot()` of `km(band = )` draw the simultaneous band as dotted lines (`band = FALSE` omits it), as the figure of `aj()` does. Values of `mark.times`
  after the end of a curve are not written.
- The figure of `rmtl(band = "simultaneous")` names its intervals simultaneous (before: pointwise).
- The help page of `km()` says that the column `se` is the standard error of the survival (before: of its logarithm); the numbers are unchanged.
- Accelerated failure time fits of `parsurv()` (Weibull, log-normal, log-logistic) take about 15% to 45% less time: the logarithms of the times are kept
  during a fit. The results are unchanged.
- numerical change: the test of heterogeneity of `fg()` with `frailty()` and an offset, weights, strata, `censoring_strata` or a censoring model. The
  log-likelihood without frailty was not computed, so the report showed `NaN` for it and "statistic 0, p-value 1" whatever the frailty variance; at the boundary (theta = 0)
  the log-likelihood of the fit was `NaN` as well. The estimates and standard errors are unchanged.
- numerical change: `fg(censoring_strata = )` with groups that are not the model strata, without delayed entry. At event times after the last observation of a group its
  subjects with a competing event no longer count in the risk set, as in `cmprsk::crr(cengroup = )` and as `fg()` already did with `entry_weights = "zhang"`; the same holds for "geskus";
  before, they kept their last weight. Fits without `censoring_strata`, or with the strata as groups, are unchanged.
- `parsurv(anc = )`: a variable of `anc` that was numeric at the fit and is text in `newdata`, or the other way round, stops `predict()` with its name (before: an
  unclear error of R, or a wrong design). `summary()` of `parsurv()` with `frailty()` names the level of the intervals of the baseline.
- `anova()` compares parametric frailty models by the same rules as models without frailty (one distribution within the other, the same scale and knots), and stops when
  the smaller model has covariates of the shape parameters (`anc`) that the larger one lacks; before, a test was given that means nothing.
- numerical change: `predict()` of `parsurv(anc = )` for new data keeps bases that depend on the data (`poly()`, `splines::ns()`, `scale()`) as at the fit; before, they were
  computed again from the new data, and the predictions were wrong. Predictions for the rows of the fit are unchanged.
- numerical change: the generalized gamma likelihood is differentiated analytically (before: by differences). Standard errors of difficult fits change (up to about 4% in a
  covariance of a small weighted example with delayed entry), and no longer depend on the floating-point setting of the computer; in ordinary fits the change is below 1e-5. Fits take less time, with delayed entry about 40% more.
- `parsurv(baseline = "pwexp")` without any event stops with the message on missing events.
- numerical change: generalized gamma models with a large shape (|Q| above about 10): the survival function far in the lower tail was taken as exactly 1, so the cumulative
  incidences of `csc(baseline = "gengamma")` and the event-free probability could add up to less than 1 (0.57 in an extreme example), and predictions could take minutes. They
  add up to 1 within 1e-14 now, in milliseconds. Other fits change by rounding only.
- numerical change: spline models (`baseline = "rp"`) with delayed entry: values of the parameters for which the cumulative hazard falls between the entry and the exit of a subject are
  refused during the fit. Before, the likelihood had no bound there, and a small stratified data set could end with an absurd log-likelihood (reported as not converged).
- numerical change: `cif_data()` and `cif_plot()` of `csc()` with a Cox baseline: the bootstrap of a fit with `cluster()` draws whole clusters (before: subjects, so the intervals were
  too narrow with dependence in the clusters); `type = "unadjusted"` with strata or delayed entry is the Aalen-Johansen estimate (of each stratum), as without them; the Aalen-Johansen curve of
  `reference = TRUE` uses the entry times of every model (before: only those of `aj()`). An incidence that is 1 up to rounding has no interval.
- numerical change: `csc(max_iter = )` reaches the Cox fits of the causes (before: always 50 iterations; converged fits are unchanged).
- `csc()`: a status without events, a cause that does not occur, `cause` above the number of causes in `predict()`, `baseline` or `scale` of a wrong length, and lists for `knots` or `cuts` stop with
  a message that names them (before: errors of R, or values silently left out). The report of a Cox fit names its offsets, as that of a parametric fit.
- `anova()` of `csc()` models compares the outcome, the knots and the scale of every cause and `cause_offset`, accepts a Weibull model within a spline model, and warns with a robust
  variance (also for `parsurv()`). `methods_used()` of a parametric `csc()` with `cluster()` shows `robust` as `TRUE`.
- numerical change: `parsurv()` and `csc()` with `baseline = "lognormal"` or `"gengamma"` and interval-censored or left-censored times. Where the survival
  probability at both ends of an interval is close to 1 (early intervals) the difference of the two lost its digits. In a data set of 5000 intervals the fit did not
  converge and took 33 seconds; now it takes 0.02 seconds and equals an independent maximisation. Cumulative hazards of these models at very early times are no longer rounded to 0.
- Faster ordering of the times in `km()`, `aj()`, `rmtl()`, the tests and the assessment functions for 4000 subjects and more; the results are identical.
- `calibration()` takes about half the time (Brier score and AUC, not used there, are no longer computed and the smooth curve is fitted once); the results are identical.
- `cox()`, `fg()` and `csc()` with a Cox baseline refuse a covariate that does not vary within the strata (`sex + strata(sex)`, also `tt(sex)`) with an error that names it, as
  `parsurv()`, `directcif()` and `csc()` with a parametric baseline did. Before, the fit was returned as not converged with every coefficient 0, those of the other covariates included. The
  parametric models name the covariate in this message (before: the stratum).
- The labels of the rows of `newdata` in `cif_data()` and `cif_plot()` are written without padding, and equal rows are numbered.
- numerical change: the same rule for a Cox model of the censoring time (`censoring = ~ ...`) with censoring groups, in `fg()` and in `directcif(estimation = "weighted")`, and for the
  Kaplan-Meier weights of the latter: the baseline of a group is not carried beyond its last observation. In a simulation with one group followed for a sixth of the time
  the former predictions of `fg()` were too low (0.369 for a true incidence of 0.393); with the rule they are not biased.
- `predict(se = TRUE)` of `fg()` computes the standard errors only at the requested times and with cumulative sums: 0.06 s instead of 20 s for 20000 subjects and 100 profiles, with
  little memory; the values are the same.
- numerical change: `fg()` and `directcif(estimation = "weighted")` with delayed entry, case weights that are not whole numbers and censoring groups that are not the model
  strata: whether a group had ended (nobody at risk any more) was decided on a sum with rounding error, so subjects with a competing event could keep an arbitrary
  weight after the end of their group. The sums are now exact. Other fits change by rounding error only.
- `predict(se = TRUE)` of `fg()` and `cif_coherent()` accept a row of a model stratum in which no event of the cause was seen: its incidence and standard error are
  zero, as without `se` (before: an error about non-finite values).
- The slow part of the vignette `adjusted-effect` is precomputed; the longest test files are not run on CRAN.
- The vignettes were checked against their output; the scripts in `inst/` run without errors with this version
  and write to the temporary folder of the session unless `out_dir` is given (before: to the working directory).
- `DESCRIPTION` and `inst/COPYRIGHTS` name every part of the C++ code that is ported from other software (R besides cmprsk); no result changes.
- numerical change: `cure()` without `init` and with covariates in the cured fraction also starts at two further points (cure coefficients -1 and +1)
  and keeps the converged fit with the highest log-likelihood; before, a single start could end in the lower of two maxima. Estimates change only where they did.
- `logrank_test()` and `gray_test()` stop on a negative time (before: accepted, as `km()` and `cox()` already refused it);
  `time_effects()` stops when `forms` is empty; the message for non-finite data now names covariates, offsets and weights besides times.
- `predict()` of parametric fits with `type = "mean"` or `"quantile"` and of cure fits with `type = "cured"` stops when `times`
  is given (these quantities do not depend on time; before, `times` was ignored), and `p` is refused unless `type = "quantile"`.
- `seed`, `tol`, `df`, `knots`, `cuts`, `lwd`, `cex`, `nimpute`, `bs_prob`, `quantiles`, `ps_formula`, `tt` and `threads` are checked
  for their range (a seed that is one finite number, a tolerance above zero, a count of at least one, ...).
  `level` (in `km()`, `aj()`, `hazard_np()`, `estimates()`, ... ), `cause`, `max_iter` and `bw` are checked in the functions that did not check them.
- `hazard_np(conf.type = "log")` warns when the upper limit is more than 100 times the estimate at some times (before: limits of order 1e11 or more were returned silently); the numbers are unchanged.
- Values without a meaning are refused where they were accepted silently or ended in an internal message (found by the validation
  stage "arguments"): `times` below zero (every function), `tt_effect(times = )` at zero, `tau` not positive, `ratio` not positive,
  `sides` other than 1 or 2, `tol` of one or more, a non-integer `seed`, `rng` other than `"R"` or `"core"`, an argument that takes
  words (`band`, `ties`, ...) given a number, `col` that is no colour, `mark.times` and `cause.names` of the wrong kind, `cause`
  beyond the causes of the model in `cif_data()` and `cif_plot()` (before: an internal error) and a vector in `partial_dependence()`
  and `predictive_bound()`, `estimand` that is not one of the three words in `model_guide()` with one event type (before:
  ignored), `times` of `model_guide()` that are not positive, `by` of `term_value()` that is no measure, `max_rows` below one,
  `horizon` not positive, `censoring_grid` that is no whole number, a numeric `link` below zero or `link` and `baseline` of the
  wrong length in `directcif()`, `knots` of `directcif()` that are not one vector per cause (before: "subscript out of bounds"),
  `knots` of `parsurv(baseline = "rp")` that are not positive (before: dropped), `status` of `decision_curve()` that is not whole
  numbers of the length of `time` (before: recycled), `newdata` and `times` of `cindex()` with a numeric score (before: ignored),
  and `truth` and `truth_at` of `sim_study()` of the wrong kind. Logical values are no longer read as counts (`B = TRUE`).
- `parsurv(baseline = )` with several names stops with a message that says what to do (before: an internal error of R).
- `logrank_test()` and `gray_test()` refuse `status`, `group` or `strata` whose length differs from that of `time`
  (before, a shorter vector was read beyond its end: a meaningless statistic or a crash), and a non-numeric `status`.
- `predict()` of a `cox()` fit with `times` and no `type` returns the survival probabilities at those times (before,
  the linear predictor, with `times` ignored); `type = "lp"` with `times` is an error.
- `logrank_test()` and `gray_test()` require `rho` to be one finite number.
- Arguments of the wrong kind (`data` that is not a data frame or has no rows, a flag that is not `TRUE` or `FALSE`, a
  number, count, time or text given as something else) stop with a message naming the argument, instead of an error from
  inside a computation.
- `plot()` of `adjusted_risk()` with several methods uses short panel titles (the long ones ran into each other).
- The results of `logrank_test()`, `gray_test()`, `pepe_mori_test()`, `fixed_time_test()`, `area_test()` and
  `rmtl_test()` have a `print` method; the bootstrap replicates and the internal record are no longer printed. The
  elements are unchanged.
- **Numerical change (correction), random streams:** the seed of a further random stream was `seed + k`, so calls with
  neighbouring seeds shared streams (covariates drawn under `seed = 1` were the uniform numbers of the event times under
  `seed = 2`). It is now derived from the pair (seed, k) by SplitMix64 (stream 0 keeps the seed). Affected: results that use
  more than one stream (simulated data, bootstraps and resampling by group or cause, random forests). Studies made by
  `sim_study()` draw their replicate seeds at random.
- **Numerical change (correction), simulation:** the numerical inversion of a cumulative hazard could return a far too large
  event time without a warning when a steep (Gompertz) hazard was combined with a small hazard early on (in one example one
  time in eight). Affected: baselines without a closed-form inverse combined with such a hazard, switching between arms, and
  other uses of the inversion. Data sets drawn with these settings before this version should be drawn again.
- `predict()` of every model stops on an argument that it does not have and on a `cause` that the model cannot give; such
  arguments were ignored before and the default result was returned. `coef()`, `vcov()`, `confint()`, `residuals()`, `plot()`
  and `as.data.frame()` refuse a `cause` that is not that of the model; `confint(parm = )` of cause-specific models is used.
- A covariate of another type in `newdata` is refused (a random forest returned a number for a character value of a numeric
  covariate).
- The result of `sim_surv()` is accepted as `data` and `newdata` by the evaluators and the other functions.
- `cif_data()`, `cif_plot()`, `dist_plot()` and `ph_test()` refuse landmark supermodels; the functions of random forests and
  `simulate()` give a precise message for other objects. Printing `term_value()` of a `csc()` model with one covariate failed.
* `predict()` of a parametric `csc()` fit and `adjusted_risk()` on it are faster (**numerical change** below 1e-10: longer quadrature panels, the same accuracy against a reference with 200 times as many, each panel still checked and halved where needed) and take `threads =` (default 2).
* **Numerical change:** cumulative incidences from `csc()` could pass 1 where very few subjects are at risk; the causes together are now limited to 1, with a warning (an extension). Values that did not pass 1 are unchanged.
* `assess()` and `compare_models()` with `landmark =` evaluate `fg()` models in competing risks: the other causes are fitted by `fg()` with the same formula and the incidences made coherent (an extension; see the help of `assess()` for its limits).
* `methods_used()` accepts every result that can use random numbers, also the plain tables and lists (`cif_data()`, `cif_plot()`, `calibration()`, `importance()`, `roc_compare()`, `area_test()`, `rmtl_test()`, `simulate()`); where no random numbers were used the seed is shown as `NULL` (before: 0 in some results). The help page of `time_effects()` says how to shorten the run.
* `time_effects()` fits the models of the forms together in the core, on `threads` threads (new argument, default 2); the results are unchanged and the run is several times shorter.
* `aj(test = "ks")` and `aj(test = "area")` record the seed they draw; the results of `area_test()`, `roc_compare()` (two markers), `simulate()`, `calibration()`, `cif_data()` and `importance()` carry it as the attribute `seed`.
* Numerical change: the pointwise intervals of the smoothed hazard of `hazard_np()` are now linear, h +/- z se cut at 0 (argument `conf.type = "linear"`), so that the upper limit stays bounded where the estimate is close to 0; `conf.type = "log"` gives the previous log-transformed limits.
* `assess()` and `compare_models()` evaluate models from a later time (`landmark = s`), also with delayed entry: the subjects event-free and under observation at `s` are kept and the risk in the window after `s` is scored (an extension of van Houwelingen 2007, checked by simulation). With delayed-entry data and no `landmark`, `assess()`, `cindex()` and `compare_models()` now stop with that advice (before: `assess()` and `cindex()` warned and followed every subject from time 0).
* `model_guide()` has the arguments `depth` and `families` of `model_scan()`; a scan that cannot run is noted and the guide is returned. The plots of a guide work with delayed entry (smoothed hazard).
* Numerical change with `seed = NULL` only: a call with several random steps draws one seed, uses it for all of them and records it; `methods_used()` shows whether the seed was given or drawn.
* `model_scan()` gains `families` (restrict or replace the candidates), `measures`, `cutoffs` and `se`, as in
  `compare_models()`; `as.data.frame()` of the result takes `what`; `depth = "full"` now tries every form of model that can be
  ranked (all distributions, links and baselines, the coherent Fine-Gray incidences, every forest split method and penalty); a scan in which no model can be compared stops. Numerical change: the standard errors in `x@per_time` now
  include the estimation of the censoring distribution by default and keep clusters together, as those of `compare_models()`.
* `assess(validation = )` no longer needs `fit =` for a fitted model of the package: the stored call is evaluated again, only when
  it gives back the predictions of the model.
* Corrected: a model of the package given in `model_scan(models = )` could be scored by its linear predictor (for example
  `sx_model("cox")`), and the figures of such a scan could draw survival for `fg_path`. A prediction outside [0, 1] is now refused
  by `compare_models()` and `model_scan()`; `causal_forest()` and `time_effects()` results are refused as risk models.
* Corrected: `decision_curve()` and `cindex()` of `cifreg_binom()` and of landmark supermodels, and `decision_curve()` of a model
  of another class, gave internal errors. `assess()` and `cindex()` warn when the data have delayed entry. A `tt` function with
  more arguments than the time, and `Event()` in the order (entry, time, status), are named in the message.

* Every base figure accepts `xlim` and `ylim`; before, most of them stopped with R's "matched by multiple actual arguments" or
  ignored them. The note under a figure is wrapped to the width of its panel, so that it is not cut under `par(mfrow)`.

* New help page `?"SurvX-figures"` (what can be changed in the base and ggplot2 figures, the limits of the base figures, and how to
  obtain the numbers drawn); the page of every figure has the section "Editing the figure and drawing it yourself".

* `autoplot()` (ggplot2) is available for every result that has a figure, also the results of `km()`, `cox()`, `cure()`,
  `turnbull()`, `frailty()`, `ph_test()`, `time_effects()`, `cum_resid_test()`, `decision_curve()`, `compare_models()`,
  `model_scan()`, `adjusted_risk()`, `rmtl()`, `cifreg_binom()`, `pseudo_glm()` and `risk_input()`; `dist_plot()` and
  `hazard_plot()` take `engine = "ggplot2"`.
* Long names are wrapped or shortened in the figures instead of being cut off; the axis of the smoothed hazard is limited to
  four times the largest point estimate.
* `brier_score()`, `auc_t()`, `calibration()` and `decision_curve()` now stop when the risks are not probabilities in [0, 1],
  when the horizon is not one positive time or the vectors differ in length, and warn when the horizon is beyond the last
  observed time; before, such input gave numbers without a message. `cindex()` and `decision_curve()` name the object when it
  predicts no risk. `sx_references()` returns the references of `decision_curve()` and `cindex()` results. No numerical change
  for valid input.
* The help pages of `assess()`, `brier_score()`, `cindex()`, `decision_curve()` and `model_scan()` have every element of the
  help standard.
* `hazard_np()` warns when the smoothed hazard is zero or negative at some times; the confidence limits are `NA` there, as before.

* **Figures (R9 step S8).** Every figure takes the texts `title`, `subtitle`, `xlab`, `ylab` and `caption` (the package text when not
  given, a string to replace it, `NULL` to remove it; `main` remains the earlier name of `title`) and switches its layers off without
  computing again (`legend`, `reference`, `interval`, `shade`, `band`, as the figure has them). The legend of the base figures is
  placed outside the data region (below the panel; above it for `plot(km())`; below all panels for figures of several panels), so
  that it never covers a curve. `cif_plot()` takes a note under the figure in `caption` (a logical `caption`, the earlier use,
  switches the subtitle); the figures of designs, power, adaptive designs, `fg_path()` and `sim_study()` take `caption` and the
  layer switches in both engines. Layout only; no numerical change.

* `term_value()` shows what each term of a fitted model is worth: the model is refitted with the term removed (or with a term
  added, `add =`) and the change of the likelihood (likelihood-ratio test, AIC, BIC with the number of events), of the
  cross-validated prediction (paired differences of `compare_models()`, Holm), of the other coefficients and standard errors, and
  of the number of parameters is reported. Terms: covariates, interactions (a main effect only with everything that contains it,
  `drop = "x*"`), non-linear forms, `strata()`, `tt()`, `offset()`, `frailty()` (half chi-square test); delayed entry, `cluster()` and
  case weights are shown by the change of the estimates only. Works with `cox`, `fg`, `csc`, `parsurv`, `directcif` and
  frailty models; `plot()` / `autoplot()`, optional bootstrap interval of the change of the AIC.
* `predictive_bound()` gives, for each subject, a time below which the event of interest does not occur with probability at
  least `1 - alpha`, calibrated on separate data by inverse probability of censoring weighting (IPCW), its augmented form
  (AIPCW) or a calibrated outcome regression (COR), for one event and for a cause under competing risks with a horizon
  (Farina et al. 2026; Ezzatabadipour and Delino, submitted). Works with `csc`, `fg`, `fg_path`, `directcif` and competing-risks
  forests; refuses delayed entry, weights, strata, offset and clusters; `plot()` / `autoplot()`, `predict()`.
* `representative_tree()` chooses the tree of a forest that is closest to all the others (distances d0, d1, weighted d1, d2 of Banerjee et al. 2012 and the weighted splitting-variable distance of Laabs et al. 2024), with a report of the distance and of the out-of-bag error against the forest; competing-risks forests are supported by an extension (ADR-037).
* `forest_tree()` lists the nodes of one tree of a forest (split, branch condition, rows, events, estimate of the terminal
  nodes) for survival, competing-risks, regression and classification forests, and `plot()` / `autoplot()` draw it (terminal
  nodes with their curves, branch widths by share of rows, `max_depth`, `hide`, texts and colours editable).

* **Numerical change.** The positive and negative predictive values of `roc_curve()` with the weighting estimator (`estimator = "ipcw"`) were a weighted count divided by an unweighted count and could lie outside [0, 1]; they are now the weighted true positives over the weighted positives and the weighted true negatives over the weighted negatives (Uno et al. 2007), equal to Bayes' rule with the weighted prevalence. The cut-offs chosen by `"ppv"`, `"npv"`, `"ppv_npv"` and `"proc01"` change with them; sensitivity, specificity and the area are unchanged.

* A model is never scored for another cause or time than the one it was fitted for: `predict()` of `fg()`, `fg_path()` and
  `cifreg_binom()` fits stops when another `cause` (or, for `cifreg_binom()`, another time) is asked for; before, the argument
  was ignored. `compare_models()` leaves such models out with the reason, as it does landmark models, curves and
  `pseudo_glm()` fits that do not model a cumulative incidence.
* **One comparison function.** `compare_models()` takes `models =`, a list of `sx_model()` descriptions of models of the
  package and of functions `function(formula, data)` for any other model. `cv_compare()` and the arguments `direct`,
  `hazard`, `constrained` and `df` are removed. Delayed entry remains unsupported.
* **Numerical change.** The cross-validation folds of `compare_models()` and of `assess(validation = "cv")` are stratified
  by the event status, as those of `model_scan()`: cross-validated values differ from earlier versions for the same seed.
  Fitted models and apparent measures are unchanged.
* Fixed: `predict()` of an `fg()` fit with `frailty()` ignored `cause`, so another cause could be scored against it; `assess()` of a forest whose formula was given as a variable stopped with an internal error.
* `compare_models()` and `assess()`: `as.data.frame(x, what = "differences")` gives the paired tests of every pair of models, with Holm-adjusted p-values; the AUC difference is printed. `compare_models()` prints likelihood-ratio tests of nested models (`what = "lr"`).
* Fixed: `anova()` gave a p-value for models that are not nested (for example exponential and log-normal, or Cox models with different strata); only nested pairs are tested now.
* **Numerical change:** `BIC()` of `cox()`, `csc()` (Cox models), `fg()` and their frailty forms now penalises with the number of events instead of the number of subjects (Volinsky and Raftery 2000), as `survival` does. `logLik()`, `AIC()` and `nobs()` are unchanged; full-likelihood models are unchanged.
* `time_effects()` and `adjusted_risk()` refuse a `landmark()` result with the reason (before: `time_effects()` of a supermodel answered for the stacked data, `adjusted_risk()` failed on internal variable names); `compare_models()` leaves out a `pseudo_glm()` fit whose predictions leave [0, 1], as `assess()` refuses it.
* `predict()` of `csc()` models forms the curves at the requested times only, and with `strata()` or delayed entry long inputs are taken in blocks: memory no longer grows with the number of events (about 1 GB before at 8000 subjects), and prediction is faster. The values are unchanged.
* `compare_models()` stops with the reason for each model when none can be compared (before: a result whose `print()` failed).
* `print()` of `compare_models()` leaves out the "Fit to the full data" block when no model has an AIC.
* `compare_models()` and `assess()` take `by =` (`"brier"`, `"auc"`, `"ibs"`): the measure that names the best model, from which the differences are taken. With only `measures = "auc"` it is now the model with the highest AUC.
* `compare_models()` takes `measures =` (`"brier"`, `"ibs"`, `"auc"`, `"calibration"`) and `se =`; the integrated Brier score is new in its result (`x@integrated`).
* **Numerical change.** The standard errors, intervals and p-values of `compare_models()` now include the estimation of the censoring distribution by default, as `assess()` does; `se = "conservative"` gives the former values.
* `assess()`: `plot()` draws a figure that the computed measures allow; `as.data.frame()` returns the numbers when only measures outside the table were asked for; the calibration slope is in the table; the validation by refitting reports the measures asked for (also O/E and ICI) and stops when none of them can be validated; the printed notes on censoring weights appear only for measures that use them; a wrong measure name is explained; with several sources and `measures = "auc"` the reference of the differences is named.
* **Numerical change.** With `cluster()` or `frailty()` in the formula, the standard errors, intervals and p-values of
  `compare_models()` are those of clustered data (the clusters were ignored before).
* `model_scan(models = )` accepts `sx_model()`.
* `assess(validation = "bootstrap")` works again: with one time every replicate failed, and with several times (the
  integrated Brier score) the call stopped with "B must be a whole number >= 10". The numbers of the AUC validated by
  `roc_curve()` are unchanged.
* `assess()` of a `csc()` fit reports the concordance index of the linear predictor of the cause-specific hazard model of
  the cause, as its help page stated; `measures = "auto"` now includes it.
* Precise messages for `assess()` given the result of `sim_surv()`, `cif_coherent()`, a test or a trial design, and for
  `gray_test()` and `logrank_test()` given a formula.
* `report()`: the default of `file` is `NULL`, which writes the same file as before for every class.
* New `cif_coherent()`: cumulative incidences of several causes, each from its own model, made to add up to at most
  one over a horizon `tau` (the projection `min(F_k, c_k)`). With `fg()` models for every cause, standard errors of the
  separate incidences and confidence intervals of both sets of curves; point predictions with `directcif()`, `csc()`,
  `fg_path()`, frailty and forest models. Register of oracles, section 116.
* `predict()` of an `fg()` fit gains `se = TRUE` (and `level`): standard errors and complementary log-log intervals of the
  cumulative incidence, from the influence functions of the coefficients and of the baseline (all weighting options).
* `cif_coherent()` and `predict()` of an `fg()` fit take `threads` (default 1); the results do not depend on it.
* **Random forests.** New `rforest()` for survival (with delayed entry and time-varying covariates), competing risks,
  regression, classification, ordinal, multivariate, unsupervised and quantile forests; split rules of `randomForestSRC`,
  `ranger` and the conditional inference test of Hothorn et al. (2006); oblique splits; balanced sampling and the RFQ rule
  for rare classes; pseudo-value forests; standard errors and intervals of predictions. New `causal_forest()` (also for
  censored survival times), `importance()` (permutation, conditional, grouped and holdout, integrated Brier score),
  `min_depth()`, `partial_dependence()`, `proximity()`, `average_effect()`, and figures of calibration, discrimination,
  performance over time, effects over time and heterogeneity. `adjusted_risk()` takes survival and competing-risks forests.
  Comparisons with other packages: register of oracles, sections 108 to 115.
* `roc_curve()`: estimators `"recursive"`, `"cox"` (Chambless and Diao 2006) and `"weighted"` (Li, Greene and Hu 2018);
  further cut-off criteria, model-based Youden cut-offs and the corrected p-value of the minimum p-value criterion;
  Venkatraman permutation test (`test = "venkatraman"`).
* New functions `roc_compare()`, `roc_multiclass()` (Hand and Till 2001), `roc_power()` (Hanley and McNeil 1982;
  Obuchowski and McClish 1997) and `roc_reg()` (ROC curves with covariates).
* `adjusted_risk()` gives a precise message for the result of an ROC analysis.
* `roc_curve(smooth = "binormal" or "kernel")`: smoothed curves of a binary outcome, the binormal curve by maximum likelihood (Metz, Herman and Shen 1998) and the biweight-kernel curve (Zou, Hall and Shapiro 1997), with `adjust =` for the bandwidth. For the kernel curve the analytic intervals of Zou et al.: pointwise band, confidence rectangles at thresholds (`thresholds =`) and the variance of the partial area. `plot()` and `autoplot()` take `band`, `intervals`, `empirical` and `partial` (`FALSE` leaves the layer out), and `caption`, `legend`, `reference`, `col`, `lty`, `lwd`.
* `roc_curve(partial = )` for time-dependent curves: the same partial area of the curve at each time (an extension, ADR-034).
* `roc_curve()` of a binary outcome: partial area under the curve over a range of specificity or sensitivity with its standardised value (McClish 1989), bootstrap intervals and paired differences (`partial`, `focus`).
* New `roc_curve()` (plan R8c stage 1, ADR-018): time-dependent ROC curves (cumulative cases, dynamic controls) by inverse probability of censoring weighting, Kaplan-Meier or nearest neighbour, and ROC curves of binary outcomes; `definition = "incident"` (stage 2): incident cases and dynamic controls (Heagerty and Zheng 2005; competing risks Saha and Heagerty 2010) with a constant, smoothed-residual or local coefficient, AUC(t) over time and a concordance index (core `sc_roc_id`); `definition = "static"`: incident cases and static controls (Cai et al. 2003), a probit or logit regression of the sensitivity on the event time with unspecified false positive rates (core `sc_roc_static`); AUC with standard errors and paired comparisons, predictive values, cut-offs, base and ggplot2 plots. `assess(measures = "roc")` uses the same routine; its numbers are unchanged. Stage 3: percentile bootstrap intervals of the AUC, of paired differences and of the cut-offs (`interval = "bootstrap"`, whole clusters) and pointwise bands of the curve (`band = "pointwise"`; core `sc_roc_at_spec`), simultaneous bands of AUC(t) (Blanche et al. 2013; `band = "simultaneous"`; core `sc_roc_simband`; `sc_roc_cd` returns the influence functions), cut-off criteria `"topleft"` and `"cost"`, `landmark =`, and the AUC validated by refitting (`fit =`, `validation =`).
* New `fg_path()` (plan R10c, ADR-033): penalised Fine-Gray regression with the LASSO, ridge, elastic net, adaptive LASSO, SCAD and MCP penalties over a path of lambda, chosen by cross-validation or BIC, with every data modifier of `fg()` except `frailty()`, more columns than events, `coef()`, `predict()`, plots and `autoplot()`. New core function `sc_fg_path`. No numerical change of existing results.
* Restricted mean time lost of the direct models (`predict(type = "rmtl")` of `directcif()`), numerical change: when the fitted incidence rose very steeply within one piece of the quadrature (a Weibull baseline of large shape) the area had a relative error up to 1e-4. Pieces are now halved where needed; other fits give the same numbers up to rounding, at the same speed.
* True restricted means of `sim_surv()`, numerical change: relative error up to 2e-3 for a survival function falling very steeply (a shape of 1000); now below 3e-10. The truths with time-varying covariates, time-varying effects and treatment switching, new in this version, are refined in the same way.
* New `sim_study()` and `expand_scenarios()` (simulator stage SIM4): scenarios of `sim_surv()` against methods of the package or user functions, with the performance measures of Morris, White and Crowther (2019) and their Monte Carlo standard errors, parallel and resumable runs, `plot()`/`autoplot()`.
* New `simulate()` methods for `cox`, `parsurv`, `cure`, `csc` (Cox and parametric) and `directcif` fits (new outcomes from the predicted curves); other fits stop with a message that names the alternative.
* New `sim_trial()`, `sim_look()` and `sim_surv(trial = )`: accrual, analyses in calendar time or at numbers of events, non-compliance and drop-in.
* `sim_surv()`: `hazard` of `baseline = "user"` may be a function `(t, x)` of time and covariates.
* `calibration()`: new `smoother = "pseudo"` with `bandwidth` (pseudo-values smoothed over nearest neighbourhoods; Gerds, Andersen and Kattan 2014), which assumes no proportional hazards. The default is unchanged.
* `sim_surv()`: covariates that change over follow-up with hazards in continuous time (`time_covariates`, `measure_times`), an `offset` per cause, a baseline by stratum (`strata`, `by`), covariates on ancillary parameters (`anc`) and a column of case weights (`weights`).
* `sim_describe()` describes baselines by stratum, offsets, ancillary covariates, time-varying covariates in continuous time, case weights and trial layouts.
* Parametric cause-specific models (`csc(baseline = )`), numerical change: predicted cumulative incidences, their standard errors and limits were inaccurate when the survival function fell steeply within one integration panel or a hazard had an unbounded derivative at zero (9e-5 in an ordinary fit examined; up to 0.3 for Weibull shapes between 0.05 and 4 and rates up to 8). Each panel of the quadrature is now checked against the identity sum_k {F_k(b) - F_k(a)} = S(a) - S(b) and refined until it holds to 1e-11, with grading towards zero that does not depend on the order of the singularity and with breaks at spline knots; panels that already satisfied it give the same numbers as before up to rounding. The truth of `sim_surv()` with parametric cause-specific hazards, including that of the separable effects, uses the same rule. No change of the fits.
* Restricted means of parametric models, numerical change (`predict(type = "rmst")` of `parsurv()` and `sample_size_surv()` with the spline estimator of the RMST): the integral of the survival function used 50 fixed panels, which was inaccurate when the function fell steeply within a panel, when the Weibull shape was small and at the cut points of a piecewise exponential model (differences up to 5e-6 in fitted models, and relative errors up to 1 in extreme cases). It is now refined where needed and agrees with closed forms to 1e-13. No change of the fits.
* `sim_surv(marker = list(time, cause, noise, intercept, slope, thresholds, rows))`: markers with a stated relation to the event (a noisy copy of the logit of the true risk, with calibration intercept and slope) and their true AUC, truncated concordance, Brier score, index of prediction accuracy, calibration curve and measures, and net benefit in `x@truth$marker`. New core functions `sc_sim_marker` and `sc_sim_marker_truth`. No numerical change of existing results.
* `sim_surv()`: user functions of time, `baseline = "user"` (`hazard` or `cumhaz`, `grid`) and a function `g` with `grid` in `tt`. The functions are evaluated by R on the grid; the baseline becomes piecewise constant and `g` linear between the grid times, with the largest approximation difference printed. The core terms of time-varying effects gain a tabulated form. No numerical change of existing results.
* `sim_surv()`: `scale = "PO"` (proportional odds; Royston and Parmar 2002) and `scale = "additive"` (additive hazards; Lin and Ying 1994) for a cause-specific hazard, with the baselines exponential, Weibull, Gompertz, `rp`, `pwexp`, `table` and `cox`. New core function `sc_sim_additive_check` (a negative additive hazard is refused); the scale code of the specifications gains the link. No numerical change of existing results.
* `sim_surv()`: two baselines of a cause, `baseline = "table"` (`times`, `cumhaz`) and `baseline = "cox"` (`fit` of `cox()` or of `csc()` with `cause`; `stratum`), turned into a piecewise exponential specification with a hazard constant between the times (Breslow 1974). The study must end no later than the last time. No core change; no numerical change of existing results.
* `sim_surv()`: `cluster` is accepted with the scales `"subdistribution"`, `"cif"` and `"cif_conditional"`. With `scale = "subdistribution"` a frailty multiplies the subdistribution hazard of the first cause (the model of `fg()` with `frailty()`; Katsahian et al. 2006). New `frailty = list(type = "marginal")` on the three scales: gamma cluster effect that keeps the cumulative incidence of the model as the marginal one (Scheike et al. 2010, eq. 1). New core function `sc_sim_cluster_uniform`; `sc_sim_sd`, `sc_sim_sd_tt`, `sc_sim_dcif`, `sc_sim_dcif_tvc` gain the argument `u1`. No numerical change of existing results.
* `sim_surv()`, stage SIM3, slice 4: competing events in discrete time with logistic hazards (`scale = "discrete"` for both of two causes; Stensrud et al. 2020, 2021), the true separable effects of a treatment (`separable = list(treatment, cause)`, discrete or cause-specific hazards; Stensrud et al. 2020, eq. 10; Martinussen and Stensrud 2020, sec. 2.4) in `x@truth$separable`, and a treatment assigned by a logistic model (`sim_binary(p, formula, coef)`). In discrete time, binary and normal covariates that change over follow-up (`time_covariates = `, data with `id`, `start`, `stop`), censoring as a discrete hazard (`censoring = list(scale = "discrete", ...)`) and their truth by the g-formula with Monte Carlo over covariate histories (`truth_paths = `; Stensrud et al. 2021, eq. 19). New core functions `sc_sim_binary_logit`, `sc_sim_normal_linear`, `sc_sim_discrete`, `sc_sim_discrete_truth`, `sc_sim_sep_cs`. No numerical change of existing results.
* `sim_surv(interval = list(visits, miss, jitter))` (simulator stage SIM3, slice 3): interval censoring by periodic examinations independent of the event (Zeng, Mao and Lin 2016; Mao, Lin and Zeng 2017), current status data as one examination; outcome columns `left`, `right`, `status` for `Interval()`. New core function `sc_sim_interval`. Not offered with `entry`, `round` or `target`. No numerical change of existing results.
* `gs_design()` with `futility = "non_binding"`, numerical change: the stopping probabilities, expected events, subjects and time under the null hypothesis (`result$stop_h0`, `result$expected_h0`, the crossing and expected figures) now assume that the futility rule is followed, as `gsDesign` and `rpact` do; they previously ignored it. The type I error still ignores the rule; boundaries and sample size are unchanged.
* `gs_monitor()` and `adaptive_crp()` with a non-inferiority design (`margin > 1`), numerical change: the hazard ratios of `gs_monitor()` were divided by the margin and `adaptive_crp()` read `hr` relative to the margin; both are now on the hazard-ratio scale. The default of `hr` in `adaptive_crp()` is `NULL` (the null hypothesis). Superiority designs are unchanged.
* `gs_monitor()`: the last analysis of a two-sided design stopped with the message "the last boundary of the design is not a single value"; it now returns the stage-wise analysis. No change of existing results.
* New vignette `simulation` (slice D2): every generator of `sim_surv()` with its model, source, example and checks.
* The text of `sim_describe()` was completed where an independent re-implementation from it showed gaps (direction of the quantiles, spline bases, scale of the shape covariates of the constrained model, streams of frailties and censoring groups, delayed-entry blocks, the SplitMix64 constants); step effects and `tvc` are listed per interval and per spline coefficient.
* `sim_surv()` with `theta`: `coef` is now refused (it was required with a `formula` and then ignored, the coefficients being those in `theta`). No simulated number changes.
* New `sim_describe()` (stage SIM, slice D1): the complete data-generating mechanism of a `sim_surv()` result (covariates, model of every event type with the values used, numbered algorithm, computation of the truth, random-number streams, source of every step) as plain text, Markdown or LaTeX; `report()` writes it to an HTML file. `sim_surv()` stores its evaluated arguments in `x@settings$spec`.
* `sim_surv()`, numerical change of two defects: a censoring model given as one specification list was silently ignored with `cure =`, and inside a group of `censoring_strata =`. Such data are now censored and differ from those of earlier development builds.
* `sim_surv()`, stage SIM3, slice 2: time-varying effects `tt` on the subdistribution hazard of the first cause (`scale = "subdistribution"`), and `tvc = list(formula, coef)` for spline baselines of `scale = "cif"` in the parametrisation of `directcif(tvc = )`. Several causes with a spline baseline, previously always refused, are drawn up to a finite `tau` (`x@truth$plateau` is then `NA`). A spline that does not increase and unknown elements of a `"cif"` cause (previously ignored) are now refused. New core functions `sc_sim_sd_tt`, `sc_sim_sd_tt_truth`, `sc_sim_dcif_tvc`, `sc_sim_dcif_tvc_truth`. No numerical change of existing results.
* `sim_surv()`, stage SIM3, slice 1: time-varying effects on the cause-specific hazards, element `tt = list(formula, g, coef, cuts)` of a cause with `g = "linear"`, `"log"` or `"step"` (or a list of such effects), proportional-hazards baselines only; data and truth by quadrature in log time and inversion of the all-cause cumulative hazard (Beyersmann et al. 2009). New core functions `sc_sim_tt` and `sc_sim_tt_truth`. Not offered with `cure` or the scales `"cif"`, `"cif_conditional"`, `"subdistribution"`. No numerical change of existing results.
* `sim_surv()`, end of stage SIM2: with `entry =` the first m subjects no longer depend on `n` (the subjects form one sequence of blocks of fixed sizes), so data with delayed entry for a given seed differ from those of earlier development builds; the printed number of cured subjects with delayed entry refers to the observed subjects; censoring that is only administrative no longer prints "independent censoring ()"; `plot()` of simulated data stops with a message; help page revised.
* `summary()` of `sim_surv()` data with continuous covariates or a frailty adds the true cumulative incidence of the whole population (marginal over the covariates and the frailty, computed by the core) against the Aalen-Johansen estimate of all subjects. The truth functions of the core accept `tau = 0` (restricted mean not computed). No numerical change of existing results.
* `sim_surv(target = list(censored = , events = ))` (stage SIM2, slice 5b): the wanted censoring proportion and shares of the causes are stated; the rate of the censoring mechanism (the upper bound of a uniform one; an exponential mechanism is added when none is given) and the hazard levels of causes 2, ..., K are solved, covariate coefficients unchanged, unattainable targets refused with the attainable range; solved parameters printed and stored in `settings$target`. Core `sc_sim_calib`. `print()` and `summary()` of simulated data now give the percentage of every cause; `summary()` adds the table of target against solved and sample values and the true against the sample cumulative incidence at three times. No numerical change of existing functions.
* `sim_surv(cure = )` (stage SIM2, slice 5): data from a mixture or promotion-time cure model, `cure = list(type, fraction, formula, coef)` with a logit link for the cured fraction (the parametrisation of `cure()` and `flexsurvcure`); the single cause of `causes` is the latency of the uncured (any baseline, PH or AFT, with covariates), cured subjects have an infinite event time and are observed as censored at `tau` or at their censoring time. The truth stored is the survival function of the population and the cured fraction (`x@truth$cure`). Core `sc_sim_cure` and `sc_sim_cure_truth`. Works with `entry`, `censoring_strata`, `round` and `cluster` (without frailty); not offered with `frailty` or the scales `"cif"`, `"cif_conditional"`, `"subdistribution"`. No numerical change of existing functions.
* `sim_surv(cluster = , frailty = )` and `cens_informative()` (stage SIM2, slice 4): clusters (`c(k, m)` or a formula naming a column), a multiplicative gamma or log-normal frailty of mean one at the level of the cluster or of the subject, shared by the causes or one per cause with a Gaussian-copula correlation, and censoring that depends on the same frailty (for the study of bias only; the printed output warns). Core `sc_sim_frailty`. The causes need a proportional-hazards baseline; not offered with `entry` or the scales `"cif"`, `"cif_conditional"`, `"subdistribution"`. No numerical change of existing functions.
* `sim_surv(censoring_strata = )` (stage SIM2, slice 3b): censoring groups. A one-sided formula gives the group of each subject and `censoring` is a named list with one mechanism, list of mechanisms or `NULL` per group level; groups draw independently. No change of existing results.
* `sim_surv(entry = )` (stage SIM2, slice 3): delayed entry (left truncation). `entry` is one mechanism of `sim_censoring` (`cens_uniform()`, `cens_exponential()`, `cens_weibull()`, `cens_dependent()`) or a function of `n`; subjects whose observed time does not exceed their entry time are discarded and redrawn until `n` are observed (Andersen et al. 1993, sec. III.3.1), the data gain the column `entry` (use `Event(time, status, entry = entry)`), `x@settings$discarded` reports the number discarded, and the stored truth is the population truth, unchanged. Not offered with `data` or `sim_fixed()` covariates (the message says why). No change of existing results.

* `sim_surv()` (stage SIM2, slice 1): `covariates = list(age = sim_normal(60, 10), sex = sim_binary(0.5), ...)` draws the covariates (new constructors `sim_normal()`, `sim_binary()`, `sim_categorical()`, `sim_uniform()`, `sim_fixed()`, or a function of `n`; core `sc_sim_cov`), `cor` joins them by a Gaussian copula, and `round = list(step = )` or `list(digits = )` produces tied times. The truth is computed at a reference row of the covariates unless `truth_at` is given. No numerical change of existing functions.

* New `sim_surv()` (stage SIM1, part A): data of survival and competing-risks models with the truth attached (Beyersmann et al. 2009, sec. 3): cause-specific hazards of the parametric families of `parsurv()` (PH or AFT, covariates from a data frame), independent and administrative censoring, cumulative incidence, survival and restricted mean of the generating model; class `SurvXSim`. New core functions `sc_sim_cs` and `sc_sim_cs_truth`. No change to existing results.
* `sim_surv()` (stage SIM1, part B, second half): `scale = "cif"` generates data from a joint model of the cumulative incidence as fitted by `directcif()` (all eight baselines, links PH, PO and a fixed generalized odds rate, one coefficient vector per cause, subjects who never fail), and `scale = "cif_conditional"` for the second cause the constrained model of Shi, Cheng and Jeong (2013) with the four time distributions and covariates of their location and shape. The exact cumulative incidence, the plateaus, the survival and the restricted mean are the truth; a specification whose plateaus add up to more than one is refused with the covariate row. New core functions `sc_sim_dcif` and `sc_sim_dcif_truth`; the specification of the direct model from the C arrays is shared (`direct_make_spec`). Numerical change: none in existing results (the temporary array of baseline shifts in the direct model is no longer zeroed when no baseline covariates are used; same values).
* `sim_surv()` (stage SIM1, part B, first half): `scale = "subdistribution"` for the first of two causes generates data with a proportional subdistribution hazard (Fine and Gray 1999, sec. 6; Beyersmann et al. 2012, sec. 5.3.6, eq. 5.59-5.61; any proper baseline and any competing distribution of the package is an extension) with the exact cumulative incidence of both causes as truth. New core functions `sc_sim_sd` and `sc_sim_sd_truth`. A formula of plain numeric columns no longer goes through `model.matrix()` in `sim_surv()` (same matrix, faster). No change to existing results.
* New `adaptive_plot()` and `plot()`/`autoplot()` of the result of `adaptive_analysis()` (stage S9, sixth slice): conditional power against the second-stage size (one curve per assumed effect, planned and re-assessed sizes marked), the overall p-value function of `adaptive_inference()` with the exact lower bound and the median unbiased estimate, and the stage-wise hazard ratios of `adaptive_logrank()` with the repeated intervals; base and ggplot2 engines, arguments `title`, `subtitle`, `xlab`, `ylab`. `adaptive_inference()` called with estimates now carries the attribute `input` (design and estimates) used by the p-value function.
* New `adaptive_logrank()` (stage S9, fifth slice): the survival layer of the adaptive designs. From the cumulative one-sided log-rank statistics, events and allocation ratios of the analyses it returns the independent-increment statistics and p-values of the stages (Wassmer and Brannath 2016, eq. 9.1), the weights from the planned events (eq. 9.3) or from an inverse normal design, the combined inverse normal statistic (eq. 9.2), the hazard ratio estimate (eq. 9.5), the repeated confidence interval of the hazard ratio (eq. 9.7) and the stage-wise estimate and standard error of minus the log hazard ratio that `adaptive_inference()` takes. New core function `sc_ad_surv`. The data-level approach by left truncation (sec. 9.1.2) is not built.

* `adaptive_design()` gains `k` (2 to 6 stages; stage S9, fourth slice): the multi-stage Fisher product test (`method = "equal_alpha"`, `"full_alpha"`, `"user"` with `cum_alpha`, one retention level per interim analysis) and the multi-stage inverse normal test (`weights`, Lan-DeMets `boundary`), Wassmer and Brannath (2016), eq. 6.17-6.19. `k = 2` is unchanged. The interim analysis and inference functions stop with a message for designs of more than two stages.

* New `adaptive_inference()` (stage S9, third slice): after a two-stage adaptive design, the overall p-value of the stage-wise ordering, the repeated p-value, the exact and the repeated lower confidence bound and the point estimates (median unbiased, adaptively weighted, fixed weighted, maximum likelihood) (Wassmer and Brannath 2016, ch. 8), valid whatever rule changed the second stage. New core functions `sc_ad_pvalue`, `sc_ad_bound`, `sc_ad_estimates`; `sc_ad_levels` now calls the same routine (`ad::design_levels`) with unchanged results.

* New `adaptive_design()`, `cond_error()` and `adaptive_crp()` (stage S9, first slice): two-stage adaptive designs by the weighted inverse normal combination test, the (weighted) Fisher product test or the circular conditional error function (Wassmer and Brannath 2016, ch. 6), with levels from the level condition, the conditional error function, and the conditional rejection probability of a planned group-sequential design (CRP principle). Figures of the rejection region and the conditional error function, both engines. New core functions `sc_ad_levels`, `sc_ad_cef`, `sc_ad_crp_gs` (no change of existing results).
* New `adaptive_analysis()` and `cp_futility()` (stage S9, second slice): at the interim analysis of an adaptive design, the decision, the conditional error, the conditional power of the second stage at a chosen effect (hazard ratio or drift) and at the interim estimate, the second-stage information or number of events that reaches a target conditional power within given bounds, and the futility level that corresponds to a conditional power threshold (Wassmer and Brannath 2016, ch. 7). New core functions `sc_ad_condpower`, `sc_ad_reassess`, `sc_ad_cef_inv` (no change of existing results).

* New `cond_power()` and `curtail_bounds()` (stage S8): conditional and predictive power of a fixed-sample log-rank reference test at an interim analysis and the stochastic-curtailment boundaries of Lan, Simon and Halperin (Jennison and Turnbull 2025, sec. 11.2-11.3). New core functions `sc_gs_condpower` and `sc_gs_curtail`; agrees with `gsDesign::gsCP` to 1e-15. No numerical change to existing results (2026-12-06).
* New `gs_monitor()` (stage S8): stage-wise p-value, equal-tailed confidence interval for the hazard ratio and median unbiased estimate on stopping a group-sequential trial (Jennison and Turnbull 2025, sec. 9.4-9.6). New core function `sc_gs_stagewise`; p-values agree with `rpact` to 4e-6 (relative); the confidence limits satisfy their defining equation to 6e-9 against 6e-5 for `rpact`. Numerical change (limit case only): the integration grid of `Stepper` returned `NaN` for a one-sided continuation region lying entirely in the far tail of the statistic (drift above about 7 standard errors); it now returns the probabilities of that region (zero to machine precision). No other result changes.
* New `gs_derived()` (stage S8): derived tests from repeated confidence intervals (Jennison and Turnbull 2025, sec. 10.3): one-sided (symmetric and asymmetric), two-sided with early acceptance (both procedures of sec. 10.3.1) and equivalence (both approaches). R layer over `gs_rci()`, no new core function; simulation reproduces R = 1.52 and the attained error 0.0227 of Table 10.3. No numerical change to existing results.
* New `gs_rci()` (stage S8): repeated confidence intervals for the hazard ratio and repeated p-values at the interim analyses of a two-sided group-sequential design (Jennison and Turnbull 2025, ch. 10), also at observed information for spending designs. New core function `sc_gs_rci`; reproduces Table 10.2 of the book, matches `rpact` repeated p-values to 9e-7 and is exact at the first analysis (2e-11 against 0.027 for `rpact`). No numerical change to existing results.
* `gs_design(equivalence = )` plans a group-sequential two-sided test of equivalence of the hazard ratio (the groups are equivalent when the hazard ratio lies between `1 / equivalence` and `equivalence`): the inner-wedge test of Jennison and Turnbull (2025, sec. 7.4.2) with the roles of the hypotheses exchanged, applied to the log-rank statistic through its canonical distribution (extension of the book, checked by a simulation of the canonical process and by a Monte Carlo with the package's own log-rank statistic). `sample_size_surv(design = )` and `power_surv(design = )` refuse an equivalence design with a message. No numerical change to existing functions.
* The legend of the base-graphics figures of `gs_design()` and `power_surv()` is now placed inside the bottom margin whatever the size of the device (it was cut off on a 7-inch device), and a long subtitle is wrapped. No numerical change.
* `gs_design()` gains fixed boundary families, `boundary = "pocock"`, `"obf"`, `"wang_tsiatis"` (with `boundary_par`, Delta) and `"haybittle_peto"` (Wang and Tsiatis 1987; Pocock 1977; O'Brien and Fleming 1979; Haybittle 1971; Peto et al. 1976), with the maximum information from the new core function `sc_gs_imax_fixed`. They agree with `rpact` and `gsDesign`. A fixed family has no futility rule.
* New `gs_design()` (group-sequential designs for the log-rank statistic, stage S7): boundaries from error spending (Lan-DeMets O'Brien-Fleming and Pocock type, Hwang-Shih-DeCani, Kim-DeMets), binding and non-binding futility by spending of the type II error, inner wedge for two-sided tests, non-inferiority margin, maximum information, events, subjects, calendar times of the analyses and the expected events, subjects and time under the null hypothesis and the alternative; class `SurvXGSDesign` with `print`, `summary`, `as.data.frame`, `plot` and `autoplot` (boundaries on the Z, p-value and hazard-ratio scales, spending functions). `sample_size_surv()` and `power_surv()` gain `design =`. New core functions `sc_gs_info_events`, `sc_gs_survival`, `sc_gs_expected` and `sc_gs_scales`. Agreement with `rpact` and `gsDesign` to 1e-5 or better. No numerical change to existing results (2026-12-06).
* New `cum_resid_test()` (ADR-030): cumulative-residual check of a joint `directcif()` fit with the supremum test by Gaussian
  multipliers (Lin, Wei and Ying 1993). `type = "time"`: the score process over time of Li, Scheike and Zhang (2015, sec. 2.1), for each
  regression coefficient and for all the coefficients of a cause. `type = "covariate"`, `"link"` and `"omnibus"` (second stage): the
  counting-process residuals of each cause cumulated over each continuous covariate, over the linear predictor, and over time and
  covariate (sec. 2.2 and 2.3 of the paper). The paper treats the semiparametric Fine-Gray model, its use for the parametric likelihood
  is an extension. Entry times, case weights, strata, offsets, time-varying effects and clusters are accepted; `plot()` shows the
  observed process with simulated ones. Weighted fits (`estimation = "weighted"`) are accepted for all four types, with the effect of the estimated censoring and entry weights in the null distribution; constrained fits stop with a message. New core functions
  `sc_directcif_cumres_time`, `sc_directcif_cumres_resid`, `sc_directcif_cumres_time_w` and `sc_directcif_cumres_resid_w`. The independent terms agree with a numerical infinitesimal jackknife to
  1e-9.
  No numerical change to existing results (2026-12-06).
* `aj()` and `km()` take `band = "ep"` or `"hw"` (equal-precision or Hall-Wellner), `band_range`, `B`, `seed` and `rng`: a
  simultaneous confidence band for the cumulative incidence of every cause (or the survival curve), by the multiplier resampling
  of Lin (1997), also with delayed entry (Dobler, Beyersmann and Pauly 2017); columns `band.lower.k`, `band.upper.k` (`band.lower`,
  `band.upper` for `km()`) in the curves. New core function `sc_aj_band`. Validated against an independent implementation of the
  process (band 1e-10 given the boundary value; boundary values within the Monte Carlo error), by a coverage study in the setting
  of Lin (1997) (Hall-Wellner 93.8 to 95.4 %; equal precision 93.2 to 95.2 % with the default range, which keeps the times with
  0.15 <= sigma^2/(1 + sigma^2) <= 0.85 instead of the limits 0.01 and 0.99 of Lin (1997) that covered 86.5 to 88.2 %; ADR-032) and, for `km()`, against `km.ci` (bands within 0.004, other transformation). `cif_plot()` draws the band of an `aj()` estimate (dashed step
  limits; argument `band = TRUE`), and `cif_data()` returns it as `band_lower`, `band_upper`. No numerical change to existing results (2026-12-06).
* `aj(test = "ks")` (two groups): Kolmogorov-Smirnov type test of equal cumulative incidence and the simultaneous band of the difference (Lin 1997, weight 1; delayed entry allowed), by independent multiplier resampling of the two groups; the band is the attribute `"diff_band"` of the tests. New core function `sc_aj_diff_band`. Validated against an independent implementation (1e-15) and by a coverage study (band 94.5 to 96.1 %, size 3.8 to 5.3 %). No numerical change to existing results (2026-12-06).
* New `link_test()`: tests the link of a `directcif()` fit, H0 alpha = 0 (proportional subdistribution hazards, default) or
  alpha = 1 (proportional odds, `null = "PO"`) against the generalized odds-rate model, for each cause with an estimated alpha
  and for all of them together. Wald (Jeong and Fine 2007, eq. (5.3)), likelihood ratio and score statistics (Klein and
  Moeschberger 2003, eq. (8.5.1)-(8.5.3)); with a robust variance the robust Wald and the
  robust score test of Lin and Wei (1989), also with clusters and for several causes together (an extension, checked
  numerically and by simulation); weighted fits get the Wald test with the variance of the fit. alpha is unrestricted,
  so every statistic is chi-square with one degree of freedom per cause. The restricted fit keeps every modifier of the model.
  Fits that did not converge, constrained fits and fits without an estimated alpha are refused with a message. Validated
  against independent computations (Wald and likelihood ratio to 1e-11, score by numerical differentiation of the
  log-likelihood). No numerical change (2026-12-06).
* `predict()` of a `directcif()` fit takes `type = "rmtl"`: the model-based restricted mean time lost to a cause up to each
  horizon in `times`, the integral of the fitted cumulative incidence from 0 (Conner and Trinquart 2021), with delta-method
  standard errors (`se = TRUE`; Jeong and Fine 2007, eq. (5.1)), for the joint, weighted and constrained estimators with every
  baseline, link and modifier. Gauss-Legendre quadrature on pieces cut at the spline knots and graded towards zero; validated
  against `stats::integrate()` of the predicted incidence (4e-15), a numerical delta method (3e-9, relative) and the
  non-parametric `rmtl()` in data drawn from the model. `type = "cif"` (default) is unchanged; no numerical change (2026-12-06).
* `directcif()` with `estimation = "constrained"` takes delayed entry (`Event(time, status, entry = entry)`), case weights
  (`weights`) and a robust variance (`robust = TRUE`, or `cluster()` in the formula; `fit@vcov_model` keeps the inverse
  information), for two or more causes and with `timing`/`shape` (ADR-029). With delayed entry every contribution of the
  likelihood of Shi, Cheng and Jeong (2013) is divided by the probability of being event-free at the entry time (Klein and
  Moeschberger 2003 sec. 3.5; an extension), validated by independent code (log-likelihood 2.4e-14, variances 2.5e-8) and a
  simulation study (1000 replications; coverage 91.5 to 95.9 % at n = 500 and 93.6 to 96.1 % at n = 2000; at n = 200 the Wald
  intervals of some parameters cover 89 to 93 % with or without truncation). `strata()`, `offset()`, `cause_offset` and `tvc`
  remain refused, with a message that gives the reason. `predict()`, `cif_data()`, `cif_plot()`, `adjusted_risk()`, `assess()`
  and `update()` use the modifiers of the fit; `compare_models()` with `cluster()` now also fits the constrained model. The
  message for `robust = TRUE` with the weighted estimator now names both estimators that take it. Results without these
  options are identical, digit for digit; no numerical change (2026-12-06).
* `directcif()` with `estimation = "weighted"` takes delayed entry (`Event(time, status, entry = entry)`), case weights
  (`weights`), `cluster()`, `strata()`, `offset()` and `cause_offset` (cause of interest), time-varying effects (`tvc`, spline
  baseline), and the weights of `fg()`: `entry_weights = c("zhang", "geskus")` (Zhang, Zhang and Fine 2011; Geskus 2011),
  `censoring_strata` (default: the model strata), Cox models for the censoring time (`censoring = ~ z`) and, with delayed entry,
  for the entry time (`truncation = ~ z`), with the same defaults and refusals as `fg()` (ADR-028). The likelihood is that of the
  weighted counting-process rows, cut at every jump of the weights and continued to the largest observed time. `variance =
  "ipcw"` (default) is the infinitesimal jackknife of every case weight with every estimated weight and Cox model recomputed,
  summed over the clusters (an extension of Fine and Gray 1999 sec. 3.2, Zhang, Zhang and Fine 2011 App. B and Bellach et al.
  2020), checked against a numerical jackknife (3e-9) and a simulation study (coverage 93.3 to 95.7 %; 2 of 48 values 93.3 % with
  the PO link at n = 200). New slots `cens_group`, `cens_z`, `trunc_z`, `entry_weights`, `cens_coefficients`, `trunc_coefficients`
  and others; `robust = TRUE` is refused with this estimator (`variance` chooses the standard errors). `predict()`, `cif_data()`
  (also the refits for other causes), `cif_plot()`, `adjusted_risk()`, `assess()` and `update()` use the modifiers of the fit;
  `compare_models()` with `strata()`, `cluster()` or `offset()` in the formula now also fits the weighted direct models instead of
  leaving them out (2026-12-06). **Numerical change** (round-off only): weighted fits without these options are now computed by
  `sc_directcif_fit2`; estimates, log-likelihood and model variance are identical, the `"ipcw"` and `"robust"` variances differ
  from earlier versions by at most 4e-12 of their largest element. `fit@diagnostics` of a weighted fit no longer has
  `n_support`. The time of a plain weighted fit is unchanged (n = 10000, PO link: 2.21 s before, 2.23 s now).
* `directcif()` with `estimation = "joint"` takes delayed entry (`Event(time, status, entry = entry)`), case weights (`weights`),
  a robust variance (`robust`, or `cluster()` in the formula), `strata()` (each stratum has its own baseline parameters for every
  cause; effects and `alpha` common), `offset()` and `cause_offset` (offsets per cause, ADR-026), and, with `baseline = "spline"`,
  time-varying effects (`tvc`: the covariate acts on the spline coefficients gamma_1, gamma_2, ... of the baseline, Mozumder et al.
  2018 eq. 21). With delayed entry every contribution is conditional on being event-free at the entry time (Klein and Moeschberger
  2003 sec. 3.5 applied to the likelihood of Jeong and Fine; an extension, ADR-027), validated by a simulation study (coverage 93.5
  to 97.2 %). Weights, clusters, strata, offsets and time-varying effects also work with interval-censored data; the constrained estimator refuses strata, offsets and time-varying effects with a message (the weighted estimator takes them since 2026-12-06, and the constrained estimator takes delayed entry, weights and clusters since 2026-12-06, entries above).
  `predict()`, `cif_data()`, `cif_plot()`, `adjusted_risk()`, `assess()` and `compare_models()` use the strata, offsets and
  time-varying effects of the fit; `compare_models()` with `strata()`, `cluster()` or `offset()` in the formula now fits the joint
  direct models instead of leaving them out (2026-12-06). Results without these options are identical, digit for digit; no
  numerical change.
* `sample_size_surv()` and `power_surv()` gain `type = "rmst"`: the comparison of the restricted mean survival times of two
  groups at a horizon `tau` by the method of Royston and Parmar (2013), `method = "royston_parmar"` (its default): RMST and
  restricted standard deviation in closed form for piecewise-constant hazards (Appendix of the paper), sample size of eq. (3) with
  the variance inflation by censoring estimated by Monte Carlo (eq. 4-5; `phi_size`, `phi_reps`, `seed`, `rng`), a hazard ratio
  that may change with time (`hr_times`), and `tau = "optimal"` for the horizon that minimises the number of subjects (or
  maximises the power). `rmst_estimator` chooses the estimator of each group: a Royston-Parmar model with 3 degrees of freedom
  (`"rp"`, the choice of the paper) or the Kaplan-Meier integral (`"km"`). `method = "simulation"` takes `test = "rmst"`, the
  test of the difference of the restricted means (eq. 6-7), with either estimator (2026-12-05). New results only; no existing
  result changes.
* `sample_size_surv()` and `power_surv()` gain `method = "simulation"` for every type: the trial is simulated `nsim` times from
  the cause-specific hazards (Beyersmann et al. 2009), with entry, loss, noncompliance and drop-in (Lakatos 1988), strata, a hazard
  ratio that changes with time, the subdistribution mixture of Fine and Gray (1999), a normal covariate (`sd_x`) and an adjusting
  covariate (`r2`, `rho`), and each trial is analysed with `test` (`"logrank"`, `"cox_score"`, `"cox_wald"`, `"gray"`,
  `"fg_wald"`; the default is the test of the closed form). The result adds the Monte Carlo standard error, the spread of the
  events, the failed analyses and the closed form of the same design; `sample_size_surv()` searches the smallest number of
  subjects whose simulated power reaches the target. Random numbers follow `seed` and `rng` as elsewhere in the package
  (2026-12-05). Validated against the closed forms, the Lakatos model and an independent simulation with `survival` and `cmprsk`
  (largest |z| 1.84 in 15 comparisons); type I error of every test 0.047 to 0.054. New results only; no existing result changes.
* `sample_size_surv()` and `power_surv()` with `type = "cox"` take `sd_x`, the standard deviation of a covariate that is not two
  groups (the hazard ratio is then per unit of the covariate), and `r2`, the squared multiple correlation of the compared covariate
  with the other covariates of the model, which multiplies the events by 1 / (1 - R^2) (Hsieh and Lavori 2000, eq. 2; 2026-12-05).
  Validated against `powerSurvEpi::ssizeEpiCont` (equal in 96 of 96 designs), the example of the paper and a Monte Carlo with
  `cox()`. Results of the existing arguments are unchanged.

* `sample_size_surv()` and `power_surv()` are about 1.3 to 1.7 times faster per design (2026-12-05): each closed-form row is
  computed by one core call. Results are identical.

* `adjusted_risk()` of a `cure()` model accepts a treatment that is a covariate of the cured fraction only (2026-12-05); before, it stopped with "the treatment ... is not a covariate of the model". The default treatment model (`ps_formula`) and the default censoring model of `method = "aiptw"` now contain the covariates of both formulas of the cure model (before: those of the latency only). Results for treatments of the latency with the same covariates in both formulas are unchanged.

* `cure()` takes case weights (`weights =`) and the robust sandwich variance (`robust = TRUE`, or `cluster()` in the formula; Lin and Wei 1989, applied to the cure likelihood as `survreg` applies it to parametric models) (2026-12-05). Whole-number weights give the fit of replicated rows; the model-based variance stays in `fit@vcov_model`. Without weights and clusters the results are unchanged (bit-identical). `strata()` and special terms in the formula of the cured fraction are refused with a message that says what to do instead.

* `parsurv()` with `frailty()` takes case weights (`weights =`), `offset()`, `strata()` (an intercept and shape parameters of its own for every stratum, one frailty distribution) and covariates of the shape parameters (`anc`), in every combination (2026-12-05). A row of weight w counts as w copies of the subject in its cluster (an extension of the likelihood of Klein 1992, checked against replicated rows and an independent implementation of the weighted likelihood). `predict()` (`frailty = "marginal"`, `"conditional"`, `"cluster"`), `plot()`, `adjusted_risk()`, `assess()` and `cindex()` use the offset, the stratum and the shape covariates of every row. With weights, `as.data.frame(fit, what = "frailty")` gives the weighted number of events of every cluster (the core routine of the cluster frailties takes the case weights). `robust = TRUE` with `frailty()` is refused with a message. Without these arguments the fit is bit-identical to the previous version (no numerical change). Against `parfm::parfm` (Weibull, 100 to 1600 clusters): parameters to 7e-5, with the SurvX log-likelihood equal or higher, and more than 1000 times faster.

* `update(fit, . ~ . - x)` keeps the `strata()`, `cluster()`, `frailty()` and `tt()` terms of the formula (2026-12-05). Before, the new formula was formed from `formula(fit)`, which shows the covariate terms only, so that these terms were silently dropped and a different model (for example a model without frailty or without strata) was fitted. `update()` with other arguments only (`update(fit, ties = "breslow")`) is unchanged.

* `csc()` with a parametric baseline takes `strata()` and `cluster()` in the formula and `robust = TRUE` (2026-12-05), as with the Cox baseline: the stratum indicators enter the linear predictor and every shape parameter of each cause (as in `parsurv()`), and the robust variance of Lin and Wei (1989) is summed within the clusters (with a robust variance the likelihood ratio tests are replaced by the robust Wald tests). `predict()`, `cif_data()` (one typical profile per stratum), `hazard_plot()`, `residuals()`, `adjusted_risk()`, `assess()` and `cindex()` use the stratum of every row. For a Weibull AFT model each cause equals `survival::survreg(Surv(time, status == k) ~ x + g + strata(g) + cluster(id))`: coefficients to 4e-9, robust standard errors to 1e-10. Fits without these terms are unchanged.

* `csc()` with a parametric baseline takes `offset()` in the formula and `cause_offset` (2026-12-05; ADR-026 addendum), with the interface of the Cox baseline: the linear predictor of cause k is `x b_k + v + u_k` (log hazard scale for PH models, log time scale for AFT models). `predict()`, `cif_data()`, `cif_plot()`, `hazard_plot()`, `residuals()`, `adjusted_risk()`, `assess()` and `cindex()` carry the offsets; with `newdata` every offset variable must be present (an error otherwise, never a silent 0). Coefficients, log-likelihoods and standard errors agree with `survival::survreg` fitted per cause to 1e-9 or better; fits without an offset are unchanged (no numerical change).

* `cif_data()` and `cif_plot()` of a `csc()` model with a cause-specific offset only (`cause_offset` without `offset()` in the formula) and strata or delayed entry no longer stop with "'list' object cannot be coerced to type 'double'"; curves for `newdata` of parametric and Cox-baseline models no longer give the warning "row names were found from a short variable" (no numerical change).

* `parsurv()` gains case weights (`weights =`), the robust sandwich variance (`robust = TRUE`, or `cluster()` in the formula; Lin and Wei 1989), a stratified baseline (`strata()`: indicator terms of the levels in the linear predictor and in every shape parameter), a known offset (`offset()`), and covariates of the shape parameters (`anc = list(shape = ~ v)`, with the natural names of the shape parameters: `shape`, `scale`, `Q`, `gamma1`, ..., `interval2`, ...; for the spline model `anc = list(gamma1 = ~ v)` is the time-varying effect `v log t`), together and in every combination, also with delayed entry and with `Interval()` outcomes (2026-12-05). Under a robust variance the likelihood ratio test is not printed (the Wald tests use the robust variance); the model-based variance is kept in the slot `vcov_model`. `predict(type = "mean")` gives the mean survival time of a parametric fit (closed forms where they exist, `Inf` where the mean is infinite: log-logistic with shape at most 1, Gompertz with a negative shape, some generalized gamma fits). `predict()`, `residuals()`, `hazard_plot()`, `plot()`, `dist_plot()`, `adjusted_risk()` and `cindex()` take the new fits. Checked against `survival::survreg` (weights, offset, clusters: 3e-11 in the coefficients), `flexsurv` (strata and `anc`: equal log-likelihoods) and `rstpm2::stpm2` (time-varying effect: 3e-8 in the log-likelihood; SurvX 10 to 20 times faster). `frailty()` takes weights, `offset()`, `strata()` and `anc` (entry above); with `robust = TRUE` it is refused with a message. Fits without the new arguments are bit-identical to the previous version (no numerical change). The message that refuses `strata()` or `cluster()` elsewhere now names `cox()`, `parsurv()` and `csc()` with a Cox baseline.

* **Numerical change (2026-12-03), `time_effects()` of an `fg()` fit:** the screening test is now the test of `ph_test()` for `fg` (Zhou, Fine and Laird 2013; with delayed entry, case weights, strata, clusters, offset, censoring groups or censoring and entry models the extension of ADR-025), whose variance includes the estimation of the censoring and entry weights; before, it was the Grambsch-Therneau score test on the censoring-weighted rows with the model-based information as variance. The screening statistics, p-values and therefore possibly the terms considered for a time-varying effect change; the comparison of the forms, the final model and the bootstrap are computed as before. The screening statistics equal those of `ph_test(fit)` to 1e-12 for every modifier. The printed result, the HTML report and `sx_references()` name Zhou, Fine and Laird (2013) for Fine-Gray models. Cox and cause-specific models are unchanged.

* `ph_test()` takes Fine-Gray models (2026-12-03): the score test of proportional subdistribution hazards of Zhou, Fine and Laird (2013), per covariate and globally, for the four time scales of `ph_test()` (`"km"` is one minus the product-limit estimate with the censoring-weighted risk set), with the plot of the Schoenfeld-type residuals of Fine and Gray (1999). The variance of the score uses the robust middle of Fine and Gray (1999), so the estimation of the censoring distribution is accounted for. The 1-df tests agree with `crrSC::psh.test` to 1e-13; for the global test SurvX uses the symmetric covariance of the efficient score, where `psh.test` uses a non-symmetric form (differences up to 0.25% on the test data). For fits with delayed entry (`"zhang"` or `"geskus"` weights), case weights, `strata()`, `cluster()`, `offset()`, `censoring_strata`, `censoring = ~` or `truncation = ~` the same test is computed on the estimating equation of the fit, with a variance that includes the estimation of the censoring and entry weights and is summed within clusters (an extension of the published test, ADR-025; checked against the numerical derivative in every case weight with the weights re-estimated, to 1e-10 with delayed entry or a censoring model, and by a Monte Carlo study of size); the printed result names the terms to which the test is extended. Fits with `frailty()` and landmark supermodels are refused with a message. No existing result changes.

* **Numerical change (2026-12-03), `fg()` with `censoring = ~` and delayed entry and case weights:** the robust and analytic standard errors of this combination treated the derivative of the score per unit of case weight as the influence of a subject; they now use the derivative in the multiplier of the case weight (the influence used everywhere else), so a constant case weight leaves the standard errors unchanged (before, weights all equal to 2 halved them). The same correction applies to the standard errors that `time_effects()` reports for an `fg()` fit with `censoring = ~` and case weights, with or without delayed entry. Coefficients, unit weights and every other combination are unchanged.

* Documentation (2026-12-02): every help page follows one structure: what the function does and its source; when to use it
  and what to use otherwise; arguments; method; value; how to read the result; assumptions and how to check them; messages
  and common problems; which other functions take the result; validation against other implementations; references with
  `sx_references()`; examples. The help of `time_effects()` with an offset in `cox()`, `csc()` and `fg()` is corrected (the
  offset is carried into the refits).

* `predict()` names the columns that `newdata` lacks ("newdata does not have the variable(s) of the model: 'x'"), the
  variables of an `offset()` term, and a factor level the model was not fitted to; `estimates()` of an object without
  coefficients, `cif_data()` of a model for one event type, and `rmst()` with vectors of different lengths or several
  values of `tau` stop with a message that names the cause (no numerical change).

* New `separable_effects()` (2026-12-02): separable direct and indirect effects of a binary treatment on an event of interest with a competing event (Stensrud et al. 2020; Stensrud et al. 2021), in discrete time: the parametric g-formula (eq. (10)) and the two weighted estimators (eq. (11) and (12)) with pooled logistic hazards, censoring weights, case weights, percentile bootstrap intervals; `randomized = TRUE` gives the weighted estimators of the sources, the default adds inverse probability of treatment weights from a logistic treatment model (an extension, ADR-023, checked by a simulation with known truth). Cumulative incidence under the four combinations of the treatment components and the total, direct and indirect effects; class `SurvXSeparable` with `print`, `summary`, `as.data.frame`, `plot`, `autoplot` and `report` (a self-contained HTML report). Covariates that change over follow-up are given as long data with `id =` (Stensrud et al. 2021, sec. 7.1; weighted estimators only). `sensitivity =` gives the sensitivity analysis of Stensrud et al. (2021, sec. 7.3) for violations of the dismissible component condition of the event of interest, with the weight of eq. (26) in the form that follows from the definition of the bias function (the printed weight has a sign and an index inconsistent with it; ADR-024, checked by exact enumeration and by a simulation with known bias). No other package implements these estimators; checked against an independent implementation (`validation/separable/`) and against the published example (g-formula of Table 1 of Stensrud et al. 2020).

* New `pepe_mori_test()` (2026-12-02): the test of Pepe and Mori (1993) for two groups, the weighted area between the cumulative incidence curves of one cause, or between the conditional probability curves (`type = "conditional"`), with the variance of their Theorem 1; weights of the paper (censoring distribution, default), of Pintilie (2006) (censoring and competing events) or 1. `aj(test = "pepe_mori")` gives it for every cause. Checked against an independent implementation (1.6e-15) and against the program of Pintilie (2006), which it equals to 1.8e-15 once that program uses the value of the weight on each interval given by the definition (the book program holds it one step behind).

* New `fixed_time_test()` (2026-12-02): equality of the survival or cumulative incidence curves of two or more groups at a time fixed in advance (Klein and Moeschberger 2003, sec. 7.8, eq. (7.8.5)), with delayed entry allowed; reproduces the worked example of the book.

* `cox()`, `fg()`, `csc()`, `km()`, `aj()`, `compare_models()`, `model_scan()` and the other functions that take a formula stop with a message naming the class when given a fitted model or a result object instead of a formula; `assess()` refuses the results of `separable_effects()` and `sample_size_surv()` with the reason.

* New `sample_size_surv()` and `power_surv()` (2026-12-02): number of events and of subjects, or power, of the log-rank test, the score test of the Cox model, the cause-specific hazard (Pintilie 2002) and the subdistribution hazard (Latouche, Porcher and Chevret 2004) of a cause; formulas of Schoenfeld (1983) and Freedman (1982) and the Markov model of Lakatos (1988) (loss to follow-up, noncompliance, drop-in, hazard ratio changing with time, staggered entry, strata); uniform entry with exact integration or Simpson's rule; result class `SurvXPower` with `print`, `summary`, `as.data.frame`, `plot` and `autoplot`. Compared with `rpact`, `gsDesign` and `powerSurvEpi` (`validation/power/`).

* **Numerical change (2026-12-02), frailty fits:** the likelihood-ratio test of no frailty reports p = 1 when the statistic is 0 (frailty variance on the boundary), the probability P(T >= 0) of the 50:50 mixture of chi-square(0) and chi-square(1) of Self & Liang (1987); before, 1/2 was reported. Positive statistics are unchanged.

* **Numerical change (2026-12-02), `turnbull()` and the interval-censored fits that use it:** the iterative convex minorant step uses the line search of Jongbloed (1998, eq. (3.1) and sec. 3.1), for which global convergence is proved, instead of step halving. The estimates change only within the convergence tolerance (log-likelihood equal to the former one and to `icenReg::ic_np` to about 5e-9 for n = 50 000); the fit is also faster (two passes per iteration fewer).

* Documentation: the source comments of the core and the references of `sx_references()` were checked against the publications (section and equation numbers corrected, 31 sources added); the Fine-Gray model with a gamma frailty is described as an extension of Katsahian et al. (2006), who use a normal random effect (no numerical change).

* `cindex(tied_censoring = "exclude")` and `assess(cindex_tied_censoring = "exclude")`: a subject censored at the time of a case is not compared with it, as in Wolbers et al. (2014), eqs. (3.2) and (3.4) (with `method = "uno"` the weight is 1/{G(T-) G(T)}). The default `"control"` is unchanged (the convention of `survival::concordance`); the two agree when no censoring time equals an event time. With competing risks, `pec::cindex` agrees with both when there are no such ties (validation/oracle_tests). Core: bit 2 of the argument `uno` of `sc_concordance`.

* References: `sx_references()` gives the pages of Bang & Robins (2005) as 962-972 and no longer lists Wilks (1938) twice; source comments of the core cite checked equation numbers (no numerical change).

* **Numerical change (2026-12-02), frailty fits:** the inner EM of the shared gamma frailty models stops on the relative change of the cumulative baseline hazard (instead of each jump) and when that change has reached the round-off floor; results are expected to differ by no more than the EM tolerance (the frailty tests against `emfrail` still pass at 1e-7), and `fg()` with `strata()`, a competing event and `frailty()` is up to 500 times faster (it could take minutes for 240 clusters).

* **Numerical change (2026-12-02), `adjusted_risk()` with case weights:** the case weights of the outcome model (`weights` of `cox()`, `fg()`, ...) now weight the standardisation average, the treatment model and stabilised weights, the Kaplan-Meier or Aalen-Johansen estimate of IPW and the censoring model, for `method = "gformula"`, `"ipw"` and `"aiptw"`; before, the g-formula and IPW ignored them silently. The estimate equals that of the data with each subject repeated as many times as its weight (checked to 1e-9; Monte Carlo with informative sampling in `validation/aiptw/mc_weights_result.txt`). Standard errors are those of frequency weights; use `B > 0` for sampling weights.

* `adjusted_risk(method = "aiptw")`: outcome models `fg()` and `directcif()` are accepted with `augment = FALSE` (with `augment = TRUE` the call stops and advises `csc()`); `cure()` is accepted; delayed entry is refused with advice to use `"gformula"` or `"ipw"`. The time grid of the nuisance functions is reduced exactly (the censoring survival jumps only at censoring times; agreement with the full grid 1e-12), and a call whose matrices would exceed `getOption("survx.aiptw_max_cells", 1.5e8)` values stops and names `augment = FALSE`. Core: argument `cw` in `sc_mlogit`, `sc_ipw_weights`, `sc_balance`, `sc_aiptw_cif`.

* `cox(... + strata(s) + frailty(id))` and `fg(... + strata(s) + frailty(id))`: one baseline hazard per stratum and one gamma frailty distribution (Balan & Putter 2019, sec. 2.1; for `fg()` the censoring weights are estimated within each stratum, Zhou et al. 2011). Equal to `frailtyEM::emfrail` with `strata()` to about 1e-7 (coefficients, variance of the frailty, log-likelihood), and at least 250 times faster. `predict()` needs the strata variables in `newdata`. `cluster()` with `frailty()` is still refused (use `variance = "bootstrap"`). Delayed entry with a frailty is refused: simulations with a known truth (60 to 400 clusters of 6) gave biased coefficients and frailty variances that did not approach the truth with more clusters; `emfrail` shows the same behaviour. Core: `sc_cox_frailty_strata`.

* **Numerical change (2026-12-02), weighted calibration in `assess()`, `calibration()`:** (1) the spline Cox calibration model (one event type) uses Efron ties also with case weights, as `survival::coxph(weights = )`; before, weighted fits used Breslow ties (results differ only when event times tie; checked against `coxph(weights, ties = "efron")` with tied times). (2) With case weights other than all 1, the risk groups of the grouped calibration table hold about equal total weight (a subject goes to the group of the midpoint of its cumulative weight) instead of equal numbers of subjects; without weights, or with unit weights, the groups are unchanged.

* `fg(... + frailty(id))` takes `offset()`, `censoring_strata`, `censoring = ~ ...`, `truncation = ~ ...` and case `weights` (a whole-number weight is the number of repetitions of the subject inside its cluster; other weights use the gamma function), and `variance = "bootstrap"` (clusters resampled, whole fit repeated). `cluster()` is still refused. The fit without these options is unchanged. Core: event rows of any non-negative weight in `sc_cox_frailty_ext`.

* **Numerical change (2026-12-02), standard errors of `assess()`:** new argument `se = c("estimated", "conservative")`. The default `"estimated"` includes the estimation of the marginal Kaplan-Meier censoring weights in the influence function of the Brier score, AUC, integrated Brier score and their differences (Blanche et al. 2013; equal to `riskRegression::Score(conservative = FALSE)` to 1e-16; checked against a bootstrap that re-estimates the weights). The standard errors, intervals and p-values of these measures are smaller than before, by up to about half of their value at late times and with heavy censoring; `se = "conservative"` gives the former numbers. The estimation of a stratified Kaplan-Meier censoring distribution and of a Cox censoring model (`censoring = ~ strata(g)`, `~ x1 + x2`) is included too (checked against `Score(cens.model = "cox", conservative = FALSE)` to 1e-17); weights supplied by the user are taken as known. `brier_score()` and `auc_t()` take `weights`, `cluster` and `se_type` (default `"estimated"`, a numerical change of their standard errors). Core: arguments `cens_type`, `cens_p`, `cens_X`, `cens_strata` of `sc_assess` and `sc_assess_integrated`.

## CRAN review, Turnbull stopping rule (2026-12-21)

* `sx_references()` returns an object of class `"SurvXReferences"` that `print()` writes; it no longer prints inside the function.
* References in DESCRIPTION use the form `Author (year) <doi:>`; tests use only declared suggested packages.
* numerical change (stopping rule only): `turnbull()` compares the change of the log-likelihood on the relative scale; with
  about 10^5 subjects it used to run to `max_iter` (867 s against 0.28 s of `icenReg::ic_np`), now 18 iterations (0.25 s); the estimate is the same.
* Arguments that take vectors (`power`, `p`, `ratio`, ...) and logical `caption` are no longer refused by the argument check.

## Messages of results that are not regression models (2026-12-17)

* `vcov()`, `confint()`, `logLik()`, `predict()`, `simulate()` and `anova()` of tests, forest tables, decision curves and
  `term_value()` results stop with a message that says what the object is; `predict()` of `csc()`, `fg()` and
  `directcif()` without `times` says that times are needed.

## New features (2026-12-02, `assess()`: case weights, clusters, registry, calibration band, `autoplot`)

* `assess(weights = , cluster = )`: case weights and clustered data in every measure (Brier score, IPA, AUC, calibration, observed/expected, ICI/E50/E90, calibration slope, integrated Brier score, ROC curve, net benefit, concordance index), also in `cindex()`, `calibration()` and `decision_curve()` (argument `weights`; `cindex()` and `calibration()` also `cluster`). The estimate is that of the data set in which subject i is repeated `weights[i]` times (checked to 7e-15 against repeated rows); the censoring distribution is estimated with the weights (Kaplan-Meier, strata or Cox censoring model). Standard errors, intervals and p-values use influence functions summed within clusters. Monte Carlo (`validation/assess_weights/results_mc_cluster.txt`): with sampling weights the unweighted estimate is biased (Brier +0.015, coverage 0) and the weighted one is not (+0.0001, coverage 0.96); with correlated subjects the cluster-robust standard error covers 0.96 against 0.92 without clusters. The core signatures of `sc_assess`, `sc_assess_integrated`, `sc_concordance`, `sc_roc`, `sc_net_benefit`, `sc_smooth_calibration`, `sc_calibration` and `sc_ipcw_weights` gained the arguments `cw` and (where a standard error is returned) `cluster`; `FineGrayModel` accepts case weights. No result changes when the arguments are not used.
* `assess_register(class, predict, score)`, `assess_unregister()`, `assess_registered()`: teach `assess()` once how to obtain the predicted risks (and a time-free score for the concordance index) of a model class it does not know.
* `assess(calibration_band = B)` and `calibration(band = B)`: pointwise percentile bootstrap band of the smooth calibration curve (whole clusters resampled when `cluster` is given). Monte Carlo coverage 0.94 to 0.945 with one event type and 0.93 with competing events (nominal 0.95; no published study of its coverage, stated in the output).
* `autoplot()` of an `assess()` result (calibration with the band, Brier score, AUC, ROC, risk distribution, decision curve) with ggplot2.

## New features (2026-12-02, `assess()`)

* `assess(measures = "ibs")`: the integrated Brier score over the given times (Graf et al. 1999), with a conservative standard error from the averaged influence functions (censoring weights taken as known), its null-model value, integrated IPA and paired differences; chosen automatically when two or more times are given. Core routine `sc_assess_integrated`.
* `assess(cindex_method = "uno", tau = )`: Uno's censoring-weighted concordance index and a truncation time `tau` for the pairs.
* `assess(measures = "roc")` (time-dependent ROC curve at one time, Blanche et al. 2013; core `sc_roc`), `measures = "slope"` (calibration slope, with a note where no accepted literature exists), and `plot(fit, what = )` with `"calibration"` (risk groups and smooth curve), `"brier"`, `"auc"`, `"roc"`, `"risk"` and `"decision"`, each with a reading line. The core call `sc_assess` takes a mask of the blocks wanted (C signature change: one more argument).
* `assess(fit = function(data), validation = "cv" | "bootstrap", folds, B, seed, rng, cluster)`: validation by refitting a user function, K-fold cross-validation (pooled out-of-fold risks) or the optimism-corrected bootstrap, with whole clusters kept together; the bootstrap carries a note that no published study validates the correction for the censoring-weighted measures.
* Times beyond the last observed time are computed by `assess()` but flagged with a warning and a note that give the reason (no subject is under observation, the censoring weights cannot be estimated, the values at those times are not interpretable; the other times are not affected, and the integrated Brier score is flagged as contaminated); `assess(beyond = "drop")` instead evaluates only the times inside the follow-up, without a warning (a note lists the times left out); a constant predicted risk is reported in the notes.
* `AdjustedRisk` results, `cindex()`, `cif_data()` and `report()` stop with a precise message for objects they cannot take.

## New features (2026-12-01, AIPTW, Fine-Gray with frailty, evaluation of external risks)

* **`adjusted_risk(method = "aiptw")`** (and `"all"`): augmented inverse probability of treatment weighting of the cumulative incidence (one event type or competing risks) with a Cox or Kaplan-Meier model of the censoring time (`censoring = `, `augment = `), influence-function standard errors and intervals without bootstrap, contrasts with log-scale ratio intervals. New core function `sc_aiptw_cif`. Checked against `riskRegression::ate` (3e-13 for one event type; 1.5e-11 for competing risks once its conventions are reproduced), a plain-R implementation and a Monte Carlo with known truth.
* **`fg(... + frailty(id))`**: Fine-Gray model with a shared gamma frailty for clustered competing-risks data (Katsahian et al. 2006), returned as a `FrailtyFit` (`predict()` gives the cumulative incidence; `adjusted_risk()`, `assess()` and the generics work). The core routine `sc_cox_frailty_ext` takes counting-process rows and row weights (the existing `sc_cox_frailty` is unchanged). Checked against `frailtyEM::emfrail` (2e-7), a plain-R likelihood, `survival::coxph(frailty)` (close, a penalised estimator) and a Monte Carlo with known truth. Not available with frailty: delayed entry, weights, offsets, strata, censoring groups, covariate-dependent censoring.
* **`risk_input()` and `assess()`**: evaluation of predicted risks from any source (models of the package or external predictions) with automatic choice of measures (Brier score, AUC, calibration, decision curve, concordance index), reasons for skipped measures and tests of the differences between sources. Classes `SurvXRisk` and `RiskAssessment`.
* `adjusted_risk()` prints the method line for every method and the reading of the contrasts for AIPTW without bootstrap.

## New features (2026-12-01, restricted mean time lost)

* **`rmtl()` and `rmtl_test()`**: the restricted mean time lost to a cause up to one or several horizons (area under the Aalen-Johansen cumulative incidence), with standard errors for each group, differences and ratios against the first group with intervals and tests, delayed entry, variance forms `"greenwood"`, `"aalen"` and `"ij"`. Class `RMTLFit`. New core function `sc_rmtl` (`rmtl.hpp`). The area agrees with `survival::survfit` (restricted mean in the state) to 3e-15, and the area and the standard error agree with `mets::cif_yearslost` to 4e-15 and 2e-15 and with a numerical derivative to 6e-12; the `survfit` standard error uses an approximation and differs by up to 1.8e-4. The covariance of the areas between the horizons is returned (`vcov()`), and `rmtl_test()` with several horizons gives the joint Wald chi-square test (new core function `sc_wald_quadratic`). `rmtl(band = "simultaneous")` gives bands that hold jointly over the horizons and `rmtl_test()` the max-|z| test with simulated p-value (new core function `sc_mvn_maxabs`, pivoted Cholesky so that a fine grid of horizons works; critical value checked against `mvtnorm::qmvnorm`). `rmtl(scale = "log")` gives positive intervals and bands with coverage closer to the nominal level in moderate samples; the default is unchanged.

## New features (2026-12-01, pseudo-observation regression)

* **`pseudo_glm()`**: regression on exact jackknife pseudo-observations of the cumulative incidence, survival, restricted mean survival time or restricted mean time lost, at one or several times
  (one intercept per time), links identity, log, cloglog and logit, `cluster()`, `offset()`, case weights; robust (sandwich) variance. Class `PseudoGLMFit` with all regression generics.
  New core functions `sc_pseudo_obs` and `sc_pseudo_gee` (ADR-017). Checked against `eventglm` (coefficients and variances to 1e-13). `variance = "corrected"`
  (plug-in variance of Overgaard et al. 2017; derivatives of the Aalen-Johansen functional computed exactly in the core, `sc_pseudo_var_corrected`; equal to `eventglm` for one time without ties, 2.5e-17; several times, weights, clusters and
  tied times are extensions checked by simulation). Delayed entry is refused.

## New features (2026-12-01, landmark supermodel)

* **`landmark(model = "fg")`: landmark supermodel**, a Fine-Gray model fitted to the stacked landmark data sets (delayed entry at each landmark, censoring at
  `landmark + horizon`, censoring distribution estimated within each landmark, variance clustered on the subject), optional `landmark_effect = ~ s` (effects and baseline
  vary with the landmark time). Class `LandmarkSuperFit` (a `fg` fit) with `predict(fit, newdata, landmark, times)`. New core function `sc_landmark_stack`. Source: Liu et al. (2019,
  arXiv:1904.09002, a preprint; the weights and the clustered variance within landmarks are an extension, ADR-016). Checked against `survival::finegray` per landmark plus one
  `coxph(cluster(id))`: coefficients 2.9e-14, robust standard errors 1.7e-15 with `entry_weights = "zhang"`, with and without tied times. Covariates measured over time: `id`, `rtime` (long data, last value carried forward,
  core `sc_locf_rows`). Simulation with known truth: bias of the predicted landmark risk below 0.002 (1000 replications). `landmark(model = "csc")`: the same stacking with cause-specific Cox models (class `LandmarkSuperCSCFit`; `predict(fit, newdata, landmark, times, cause)`); checked against `dynamicLM` (coefficients 4e-14; its predicted risk differs by up to 1.4e-3 because it takes the survival after each jump, reproduced to 1.7e-16) and against a simulation with known truth (bias below 0.001). `cifreg_binom` as the model is not yet available.

## New features (2026-12-01, landmark supermodel, binomial)

* **`landmark(model = "binom")`: landmark supermodel with direct binomial regression** of the risk in `(s, s + horizon]` (`cifreg_binom` on the stacked data, time counted from the landmark, censoring distribution estimated within each landmark, influence terms summed over the rows of a subject; `link`, `censoring`, `variance` through `...`). Class `LandmarkSuperBinFit` with `predict(fit, newdata, landmark, type)`. The estimating equation is that of Scheike, Zhang and Gerds (2008); the use on stacked landmark data is an extension (ADR-016). Checked against `mets::binreg(type = "I")`: coefficients 3.7e-11, clustered analytic standard errors 3.5e-12 (tie-free); with tied censoring times the difference of 4.6e-5 is the tie convention of the censoring jumps (reproduced). `landmark(variance = )` is now passed on to `fg()`/`csc()`/`cifreg_binom()` for `model != "aj"` (it was refused for every value).

## New features (2026-12-01)

* **`landmark()`: landmark Aalen-Johansen estimates** of the cumulative incidence given event-free at one or more landmark times, optional
  prediction window `horizon` (van Houwelingen 2007; Putter and Spitoni 2018). New core function `sc_landmark_select` (selection of the subjects
  and shift of the times). Checked against `survival::survfit` on the hand-built landmark data (max |difference| of the curves 2.2e-16, standard
  errors 8.2e-16) and `mstate::probtrans(predt = )` (curves 4.4e-16; standard errors 9e-16 with the Greenwood variance settings of `mstate`; its default Aalen form differs). No result of an existing function changes.
* **`aj()` and `landmark()`: delayed entry and three variance forms.** `Event(time, status, entry = )` is accepted (risk set: entry < t <= time; Gray's test is not
  given with entry); `variance = "greenwood"` (default, unchanged), `"aalen"` (Aalen/Poisson increments) and `"ij"` (infinitesimal jackknife, the form of `survfit` with
  entry). Checked against `survfit` and `mstate` to 1e-15. New core function
  `sc_aalen_johansen_ext`. The Rd statement that `survfit` differs slightly from `aj` was replaced by these measurements.
* **`area_test()` and `aj(test = "area")`: area-between-curves test of two cumulative incidence functions, with delayed entry.** Statistic
  sqrt(n) * integral |F1 - F2| dt over a fixed interval with a wild bootstrap null distribution (Mack, Ditzhaus, Munko and Pauly 2026, arXiv:2601.16368,
  a preprint; multipliers Poisson(1) - 1 (default), Rademacher or normal). It is not Gray's test; it is the only comparison of two cumulative incidence
  curves available with left truncation (no form of Gray's test with entry has been published). New core function `sc_area_test`. Checked: the statistic
  against `survival::survfit` integrals (max |difference| 8.0e-15, no entry, entry, ties), the bootstrap statistics against a plain-R implementation of
  the same definition with the same multipliers (2.2e-15); Monte Carlo of the size and power in `validation/area_test/`.
  The small-sample rescaling of the multipliers in the paper is not implemented. `aj()` has new arguments `test`, `B`, `seed`, `rng`; the default
  (`test = "gray"`) is unchanged.
* **`aj()` and `landmark()` with delayed entry warn** when fewer than 10 subjects are at risk at the first event time of a group (unstable earliest estimates; Monte Carlo of the Greenwood and infinitesimal-jackknife variances: the two forms agree, the default is unchanged). No result changes.

## Numerical change

* **`ph_test()` (and the screening of `time_effects()`) now agree with `survival::cox.zph` for fits with tied times and for case
  weights.** Two causes of the earlier differences: (1) for an Efron fit with tied events, `cox.zph` computes the score test of the
  Efron partial likelihood (Efron 1977), while SurvX used the Breslow risk-set moments; (2) a case weight of an event multiplies its
  score and information, which SurvX had left out. Without ties and without weights nothing changes; with Breslow ties and without
  weights nothing changes; with Efron ties (the default) or weights the statistics change (in the test data by 22% to 26% for the
  heaviest ties). New test `test-ph-efron.R`: 1e-9 to 1e-8 against `cox.zph` for both tie methods, all four transforms, strata,
  delayed entry and weights. `sc_ph_test` has a new argument `efron`.
* **`fg()` with delayed entry now uses the weights of Zhang, Zhang and Fine (2011) by default** (`entry_weights = "zhang"`;
  decision of 2026-11-30). Without tied times they are identical to the weights of Geskus (2011) (Bellach et al. 2020, Suppl.
  B.3; checked: coefficients agree to 1e-8), so such fits do not change. **With tied times the coefficients change slightly**
  (about 4e-3 in the test data of the validation study); `entry_weights = "geskus"` gives the previous results.

* **`fg()` with weights, `strata()`, `cluster()`, `offset()` or `censoring_strata` and no delayed entry now uses the forward-backward
  scan (plan R5) and its robust variance includes the estimation of the censoring distribution.** Coefficients, model variance,
  log-likelihood and baseline equal the earlier expanded-data fit to round-off (1e-16 in the tests, with and without ties); the
  **robust variance of these fits changes** (it used to treat the censoring weights as known; now Fine-Gray sandwich with the
  censoring term of each group, summed over clusters). Checked against the numerical infinitesimal jackknife of the case weights
  (relative difference 2e-4 to 8e-4; the known-weights form 2e-3 to 3e-3) in `test-fg-scan.R`. With delayed entry nothing changes.

* **`fg()` with delayed entry: the default `variance` is now `"analytic"` (decision of 2026-12-01; plan R6).** It was `"robust"`,
  which treats the estimated weights as known. **The reported standard errors and `vcov()` of fits with delayed entry change**
  (coefficients unchanged); the robust variance stays in `fit@vcov_robust` and `variance = "robust"` gives the old default. Without
  delayed entry nothing changes (default `"robust"`). Basis: Monte Carlo of `validation/fg_variance/mc_analytic.R` (1000 replications,
  8 settings): SE/SD 0.90-1.03 against 0.88-1.03 for `"robust"`, never worse; the bootstrap (0.95-1.04) remains the most accurate for
  n below about 300 (see `?fg`).
* **New: `fg(variance = "analytic")` (plan R6).** The exact infinitesimal jackknife of the case weights (Zhang, Zhang and Fine 2011;
  Bellach et al. 2020; ADR-012), so the standard errors include the estimation of the censoring, entry and all-cause distributions.
  Works with delayed entry (both `entry_weights`), ties, case weights, `strata()`, `cluster()`, `offset()` and `censoring_strata`;
  without delayed entry it equals `"robust"`. Checked against the numerical infinitesimal jackknife (every weight re-estimated):
  relative difference 7e-11 to 3e-9 in 8 designs (`test-fg-analytic.R`); the weights-known robust variance differs from it by
  2e-3 to 1e-2. Cost: one pass over the expanded rows, O(n m). No default was changed at that stage.

## New features (plan R8, step 3: direct binomial regression)

* **S3 compatibility of the model classes (checked for `cox`, `fg`, `csc`, `cifreg_binom`, `directcif`, `parsurv`, frailty and cure models).** `plot()` of a `cifreg_binom()` fit draws the effects as a forest plot; `residuals()` of a `directcif()` fit stops with a precise message instead of an internal error. The regression generics (`coef`, `vcov`, `confint`, `logLik`, `nobs`, `residuals`, `formula`, `update`, `model.matrix`, `predict`) applied to the result of `km`, `aj`, `turnbull`, `hazard_np`, `ph_test`, `time_effects`, `compare_models` or `model_scan` now stop with a message that says the result is an estimator or a table and names what to use. `predict(fit, times = )` of `km()` and `aj()` returns the estimates, standard errors and intervals at the chosen times as a data frame (step-function look-up in the core; checked against `survfit` to 1e-12). New test `test-s3-compat.R`.

* **New `cifreg_binom()`: direct binomial regression of the cumulative incidence of one cause at a fixed time** (Scheike, Zhang and Gerds 2008),
  logit or complementary log-log link, inverse probability of censoring weights from a Cox model for the censoring time (`censoring = ~ ...`,
  `censoring_strata = ~ ...`), case weights, `offset()`, `cluster()`, and a variance that includes the estimation of the censoring model
  (`variance = "analytic"`, default) or the sandwich with known weights (`"robust"`). `predict()` returns the risk at the time. New core routine
  `sc_binreg_fit`. Checked against `mets::binreg(type = "I")`: with no censoring covariates (Breslow baseline) coefficients and standard errors
  agree; with a Cox censoring model the coefficients agree to 4e-15 and the analytic standard errors are smaller than those of `mets`, which
  correspond to the known-weights form (the analytic influence equals the numerical infinitesimal jackknife to 3e-11; Monte Carlo SE/SD 0.96-1.05).
  Not offered: the augmented estimator (type II of `mets`), delayed entry, model strata.

## New features (plan R8, step 1: covariate-dependent censoring)

* **`time_effects()` accepts a model fitted with `fg(censoring = ~ ..., truncation = ~ ...)`.** The weighted counting-process rows are computed
  by the core from the two Cox models (`sc_fg_expand_ext` with `p_cens`, `Z_cens`, `p_trunc`, `Z_trunc`; model strata are allowed without delayed
  entry, not with it). With constant effects the fit on these rows equals `fg()` (max difference 6e-10 in the coefficients, 7e-12 in the predictions, over
  the cases with case weights, an offset, strata, and with entry and a truncation model). The standard errors of the final fit are the sandwich of the
  exact influence of every case weight (new core function `sc_fg_tv_var`; time-varying design `x B(t)`), which includes the estimation of the two Cox
  models; it agrees with the numerical jackknife of the whole procedure to 7e-11 (entry and truncation model) and 3e-9 (censoring model only), and equals
  the analytic standard errors of `fg()` for constant effects. Not available with model strata or censoring groups, or when the split is made at
  quantiles (the standard errors then treat the weights as known and a note says so).
* **Speed of `fg(censoring = ~ ..., truncation = ~ ...)` with delayed entry.** The influence of the case weights is now computed with prefix sums over
  the event times (O(m (n + J) p^2) instead of O(n^2 m)); n = 2000 takes 0.2 s instead of 26 s; results agree to 1e-14 (relative).
* **`fg(censoring = ~ ..., truncation = ~ ...)` with delayed entry (ADR-013, addendum; plan R8 step 2).** `censoring = ~ ...` now also works
  with delayed entry (Cox model for the censoring time with the risk set `entry < s <= time`), and the new argument `truncation = ~ ...`
  lets the distribution of the entry time depend on covariates: a Cox model in reversed time gives every subject the case weight
  `1 / H(Y | z)` (case-weighting estimator of Vakulenko-Lagun et al. 2022; reverse-time hazard of Wang, Ying and Xu 2024). Without
  `truncation` the entry law is marginal. The combination with the Fine-Gray score is an extension of these sources; the variance
  (`"analytic"`, the default with entry, also `"robust"`) is the exact infinitesimal jackknife that includes the estimation of both Cox
  models. `print` reports the distribution of the weights `1/H` and warns when some exceed 10. Checked against an independent numpy
  implementation (coefficients and standard errors to 1e-10) and against the numerical jackknife of the case weights with every model
  refitted (2.3e-11). Monte Carlo (n = 300, entry and censoring depending on covariates): the estimate is unbiased, but the standard
  error is 20-26% too small and the coverage 0.87-0.93 because of the heavy tail of the weights; the bootstrap does not remove this.
  Not yet available with model strata or `censoring_strata`; dense implementation, cost about O(n^3) (n = 1000: 2 s, n = 2000: 18 s);
  `time_effects()` is refused. **C API:** `sc_fg_fit` has new arguments `p_trunc`, `Z_trunc` and outputs `trunc_beta`, `trunc_var`,
  `trunc_weight`; `sc_fg_fit_baseline` has `p_trunc`, `Z_trunc`. No existing result changes.
* **`fg(censoring = ~ z1 + z2)`: a Cox model for the censoring time (ADR-013).** The Fine-Gray weights of subjects with a competing
  event use the censoring distribution of the subject, `G_i(t) = exp(-exp(z_i gamma) Lambda(t))` (Breslow baseline per censoring
  group, common coefficients), instead of the Kaplan-Meier estimate. This removes the bias of the coefficients when censoring depends on
  covariates (Monte Carlo, 1000 replications, n = 400, true 0.5: Kaplan-Meier weights gave 0.427, coverage 87.5%; `censoring = ~ x`
  gave 0.492, SE/SD 1.03, coverage 95.8%; with censoring independent of x both gave 0.507; `validation/fg_cens_cox/mc.R`). The robust and
  analytic variances include the estimation of the censoring model (exact first-order expansion; an extension of Fine and Gray 1999).
  Works with weights, `strata()`, `cluster()`, `offset()`, `censoring_strata`, ties, `predict()`, `residuals(type = "dfbeta")`,
  `cif_data()`/`cif_plot()` and the bootstrap. Refused for now: delayed entry (-8 in the core) and `time_effects()`. Slower than the
  scan: the weights are dense (cost: competing subjects x event times per iteration). New fit slots `cens_z`, `cens_formula`,
  `cens_coefficients`, `cens_vcov`. Tests `test-fg-cens-cox.R` (70 expectations): coefficients vs `coxph` on hand-built weighted
  counting-process rows 1.2e-15, model variance 1.1e-15 (relative), censoring model vs `coxph` 4.4e-16; analytic variance vs the
  numerical infinitesimal jackknife (censoring model re-fitted) 2.9e-10 (relative), influence rows 1.4e-9. No result of an existing call changes.
  C API: `sc_fg_fit` and `sc_fg_fit_baseline` take `p_cens`, `Z_cens` (and `sc_fg_fit` the outputs `cens_beta`, `cens_var`) after `cens_model`.

## New features (guard rails, plan R7)

- `residuals(fit, "dfbeta")` and `"dfbetas"` for `cox()`, `csc()` (per cause) and `fg()`: the influence of every row on the coefficients (as `survival::residuals.coxph`, agreement 1e-16). For `fg()` the rows come from the core (`infl` of `sc_fg_fit`): the exact infinitesimal jackknife of the case weights with delayed entry, the Fine-Gray score plus the censoring term without it; one row per cluster with `cluster()`; their cross product is the `"analytic"` variance. New core function `sc_dfbeta`; `SX_fg_fit` has two new arguments.

- `cif_data()` / `cif_plot()` warn when Fine-Gray models of different causes give cumulative incidences that add up to more
  than 1 at the same covariate profile (Austin et al. 2022; Bonneville et al. 2024). The sums and the comparison run in the core.

## New features (plan R4, in progress)

* **`fg()` accepts `weights`, `strata()`, `cluster()`, `offset()`, `censoring_strata` and `entry_weights`** (ADR-012), in every
  combination and with or without delayed entry. Case weights enter the estimates of the censoring, entry and all-cause
  distributions as well as the score (integer weights = repeated rows, zero weight = removed row); the censoring and entry
  distributions are estimated within `censoring_strata = ~ expr` (default: the model strata); `cluster()` sums the score
  residuals for the robust variance and makes `variance = "bootstrap"` resample whole clusters; `offset()` is added to the linear
  predictor and `predict()` needs its variables in `newdata`. These fits use the new core function `sc_fg_fit` (the Fine-Gray data
  are expanded and a weighted, stratified Cox model is fitted); without delayed entry and without any of these arguments the fast
  scan and the Fine-Gray robust variance are used as before. **The sandwich variance of the new path treats the estimated
  weights as known** (`variance = "bootstrap"` includes them; the analytic variance is plan step R6). Oracles: `survival::finegray`
  + `coxph` (coefficients, naive and robust variance, baselines; `tests/testthat/test-fg-fit-core.R`, `test-fg-interface.R`,
  `test-fg-expand-ext.R`) and identities. `cif_data()` and `cif_plot()` work with these models (curves from the baseline of every
  model stratum; newdata rows carry their offsets, the typical profile uses the mean offset, the sample average the sample
  offsets, `type = "unadjusted"` ignores the offset; the bootstrap resamples clusters and refits in R with the extras; tests
  `test-cif-fg-extras.R`); `time_effects()` works with them and with `offset()` in `cox()` and `csc()` (shared and `cause_offset`): the offset and the model strata, weights, clusters and censoring groups travel with the split rows, the score test and the predictions carry them (`test-te-offset.R`: an `offset(0.3 * x)` shifts the coefficient of `x` by -0.3 and leaves the other coefficients and the predictions unchanged; integer weights = repeated rows). `adjusted_risk()` and `cindex()` work with them;
  **bug fix:** the bootstrap of `adjusted_risk()` re-evaluated `weights = ` of the model call against the original vector, so a
  refit in a resample used the weights of the wrong rows; the weights now travel with the resampled rows (`cox()` and `fg()`;
  `test-adjusted-fg-extras.R`). `compare_models()`, `model_scan()` and `cv_compare()` accept `strata()`, `cluster()` and `offset()` in the
  formula (`cluster()` groups stay together in the folds); a model that cannot use them (`directcif()`) is left out with a warning that gives the reason (`model_scan()`: in its `checks` column), never fitted without them. `survival::finegray` ignores case weights when it estimates the censoring distribution, so it is no
  oracle for weighted fits; with tied times it differs from SurvX by about 1e-3 (existing behaviour).

## Internal

* **The last numerical steps written in R moved to the C++ core** (core-boundary audit, `docs/CORE_AUDIT.md` items M1-M11):
  Schoenfeld residuals, information-criterion differences and the choice of form in `time_effects()`, the plateau rule of
  `model_scan()`, the derived bootstrap seeds, the ranking key of `plot(<ModelComparison>)`, numbers at risk (`summary()` of
  `km()`, risk table of `cif_plot()`), the values at `mark.times`, the "sum of risks > 1" note and the interval of the ranking
  plot. New core functions `sc_count_at_risk()` and `sc_which_extreme()`. **No result changes**: before and after the change,
  the outputs of these functions were bit-identical and the plots byte-identical (checked on Windows, R 4.6.0).

## Bug fixes

* **`offset()` in a formula is an error.** `stats::terms()` takes `offset()` out of the terms and `stats::model.matrix()` leaves it
  out of the design, so `cox(Event(time, status) ~ age + offset(w), d)` (and the other models, `km()`, `turnbull()`, the `cure =`
  formula and `ps_formula`) was fitted *without* the offset and without a word. The formula is now refused with
  `offset() is not supported in SurvX formulas: offset(w)`, as the Python package does.
* **Predictions for new data with `strata()`, `cluster()` or `frailty()` terms.** `stats::drop.terms()` removes the `predvars`
  and `dataClasses` entries by the position of the dropped *term*, but they are lists of *variables*; when the two orders
  differ (for example `age:sex + strata(site) + w`: terms `strata(site)`, `w`, `age:sex`, variables `age`, `sex`, `strata(site)`,
  `w`) the design matrix of new data was built from the wrong expressions: an error, or wrong values (stored knots of
  `splines::ns()`). The entries are now rebuilt by the text of the variables (`.sx_drop_terms()`). Fits on the training data
  were not affected; formulas whose special term is last, or that have no interaction before it, were not affected either.

## New features (offset, plan R3, in progress)

* **`cox()` accepts `offset()`** (ADR-011): `cox(Event(time, status) ~ x + offset(lp), d)` fits `h0(t) exp(x b + o)` with `o` a known term
  (the sum of all `offset()` terms). It works with `ties`, `strata()`, `cluster()`, delayed entry, `weights`, `robust`, `tt()`, and in
  `predict()` (`type = "lp"` is `x b + o`, **not centred**; survival is `exp{-H0(t) exp(x b + o)}` with `H0` the baseline at `x = 0`
  and offset 0, as `survfit(fit, newdata)` of survival), `residuals()`, `ph_test()` and `plot()`. `predict(newdata)` needs the
  variables of the offset in `newdata` (an error, never a silent 0). Agreement with `survival::coxph(offset =)` (coefficients, variance,
  log-likelihood, martingale residuals, robust variance, `tt()`) and with `survfit(newdata)`: see `tests/testthat/test-cox-offset.R`.
  Note: `predict(<coxph>, type = "lp")` of survival centres `x` but not the offset, and `basehaz(centered = FALSE)` is the baseline at
  the *mean* offset; SurvX keeps one uncentred convention. `cox(... + frailty(id) + offset(o))` works too (the Breslow baseline and the linear predictor carry the offset; `predict()` needs its variables in `newdata`; checks: `tests/testthat/test-frailty-offset.R`, identities only, since `coxph(frailty)` is another frailty model); `parsurv()` with `frailty()` still refuses offsets. Not yet available with an offset (an error says so): `time_effects()`; `fg()` still refuses `offset()`. Results without an offset are unchanged (bit-identical).
* **`csc()` accepts `offset()` and the new argument `cause_offset`** (Cox baseline; ADR-011): `offset(v)` in the formula is added to the
  linear predictor of every cause, and `cause_offset = list("1" = ~ o1, "2" = ~ log(w))` adds an expression to one cause only
  (either or both; for cause k the model uses `x b_k + shared + cause k`, the sum formed in the core). It works with `ties`, `strata()`,
  `cluster()`, `robust`, delayed entry, `predict()` (both the core path and the strata/entry path; the variables of every offset
  must be in `newdata`, an error otherwise), `residuals()` and `ph_test()`. Agreement with one `survival::coxph(offset =)` per cause
  and with `survfit(newdata)` baselines: `tests/testthat/test-csc-offset.R`. `csc()` with a parametric baseline still refuses offsets;
  `time_effects()` refuses a `csc()` model with an offset for now. Results without an offset are unchanged (bit-identical).
* **`cif_data()` and `cif_plot()` accept a `csc()` model with `offset()` / `cause_offset`** (plan R3, decision of 2026-11-30): with
  `newdata` the variables of every offset must be in `newdata` (an error otherwise); the typical profile uses the sample mean of each
  offset (the description says so); the marginal curve uses the offsets of the sample; `type = "unadjusted"` ignores them; the bootstrap
  resamples the offsets with their subjects (core path and the refitted path for strata or delayed entry). The `.C` signature of
  `SX_cif_bootstrap` has six new arguments (32 in all). Tests: `tests/testthat/test-cif-offset.R` (curves vs `coxph` + `survfit(newdata)`,
  marginal and profile vs `predict()`, core path = refitted path, shared offset = the same offset per cause, offset 0 = no offset).

## New methods

* **Further measures of prediction performance** (C++ core, `src/survcore/assess.hpp`):
  * New `cindex()`: Harrell's and Uno's concordance index, and with competing risks the C index of
    Wolbers et al. (2009) and its inverse-probability-of-censoring weighted version (Wolbers et al.
    2014); without competing events these are exactly Harrell's and Uno's. With the
    infinitesimal-jackknife standard error of
    `survival::concordance`, in O(n log n) time (binary indexed trees). For a fitted model it uses
    the linear predictor (Cox) or the predicted risk at one time. The summaries of `cox()`, `csc()`
    and `parsurv()` show Harrell's C. C is not added to the comparison tables: it is not a proper
    measure for risks at a time horizon (Blanche, Kattan & Gerds 2019).
  * Standard errors of the Brier score and the AUC from influence functions with the censoring
    weights taken as known (as `riskRegression::Score(conservative = TRUE)`):
    `brier_score(se = TRUE)`, `auc_t(se = TRUE)`.
  * `calibration()` also returns the observed/expected ratio with its interval and the integrated
    calibration index ICI with E50 and E90 (Austin, Harrell & van Klaveren 2020; Cox or Fine-Gray
    calibration model on a natural spline of cloglog(risk)), and the smooth calibration curve.
  * `compare_models()`, `cv_compare()` and `model_scan()` (`x@per_time`) report, apparent and
    cross-validated, the standard errors and intervals of the Brier score and AUC, the paired difference of each
    model from the one with the lowest Brier score with its standard error and p-value, O/E with its
    interval, ICI, E50 and E90. All existing columns are kept. `print()` shows them; `plot()` has
    the measures `"ici"` and `"oe"` and draws intervals for the Brier score, AUC and O/E.
  * `model_scan()` adds the time-averaged (integrated) AUC over the grid (`iauc_cv`) and the mean
    ICI (`ici_cv`) to its table and printout.
  * New `decision_curve()`: net benefit of deciding by predicted risks at a time horizon over a
    range of thresholds, against treating all and none (Vickers & Elkin 2006; Kaplan-Meier or
    Aalen-Johansen among subjects above the threshold, Vickers et al. 2008), with `print()`,
    `plot()` and `as.data.frame()`.
  * New `anova()` method: likelihood-ratio tests of nested models (Cox and cause-specific Cox:
    partial likelihood, as `survival::anova.coxph`; parametric, cure, frailty, joint and
    constrained direct models: full likelihood). Refused for Fine-Gray and weighted direct models,
    whose pseudo-likelihoods do not give valid tests.
  * Every number is computed in the core (intervals, time-averaged AUC, likelihood-ratio tests);
    R only formats and draws. New C API entries `sc_assess`, `sc_concordance`, `sc_net_benefit`,
    `sc_smooth_calibration`, `sc_mean_curve` and
    `sc_compare_models3` (the comparison that also returns the predicted risks it scored). The
    memory check covers them (gcc ASan + UBSan and clang UBSan: 26628 calls; valgrind: 6657 calls, 0 errors, no leaks; invalid inputs refused 11 of 11).
  * New vignette 7, "Assessing and comparing prediction models" (`vignette("prediction", "SurvX")`):
    every measure, what it means and how to report it. Vignettes 1, 2, 3, 5 and 6, the README, the
    help pages (`?brier_score`, `?compare_models`, `?cv_compare`, `?model_scan`, `?SurvX`,
    `?"SurvX-methods"`) and `sx_references()` (new topics `cindex`, `decision_curve`, `anova`,
    `tt_effect`) are updated.
  * New quick check `validation/check_assess.R` (about a minute): every measure against the
    reference packages and a direct computation of the C index over all pairs, with the numbers of
    both packages printed for every disagreement.
  * Validation suite (`validation/R/07_assess.R`): against `survival::concordance`,
    `riskRegression::Score`, `survival::survfit`, `survival::coxph` with `splines::ns`,
    `survival::finegray`, `dcurves::dca`, `survival::anova.coxph` and `survreg`.

* **Interval-censored data** (the event is only known to lie between two visits):
  * New `Interval(left, right, cause)` outcome: interval-, left- and right-censored and exact times
    can be mixed in one data set.
  * New `turnbull()`: the Turnbull non-parametric maximum likelihood estimate of the survival curve
    (EM-ICM hybrid of the self-consistency and iterative convex minorant algorithms in compiled
    code, convergence checked on the Kuhn-Tucker conditions), by group, with bootstrap bands,
    medians with intervals, the range of survival values that the data leave unidentified within
    the innermost intervals, and a logrank-type test with Finkelstein scores and permutational
    variance. `print()`, `summary()`, `plot()`, `predict()`, `as.data.frame()`.
  * `parsurv()` fits every family (exponential, Weibull, Gompertz, log-normal, log-logistic,
    generalized gamma, Royston-Parmar spline, piecewise exponential; PH and AFT) to `Interval()`
    outcomes by the full likelihood with exact derivatives; `plot()` and `hazard_plot()` compare
    the fit with the Turnbull estimate.
  * `directcif()` (joint estimation) fits the direct parametric models for the cumulative
    incidence to interval-censored competing risks data with a known cause, using
    `F_k(R) - F_k(L)`.
* **Shared gamma frailty**: `+ frailty(id)` in the formula of `cox()` (Breslow baseline profiled
  out by EM, Newton on the profile likelihood of the coefficients and the frailty variance, whose
  curvature gives standard errors that account for the estimation of the variance) and of
  `parsurv()` (every family, marginal likelihood with exact derivatives). The output gives the
  conditional hazard ratios, the frailty variance with its interval, the likelihood ratio test of
  no frailty (half chi-square), Kendall's tau, the empirical Bayes frailty of every cluster, and
  `predict(fit, frailty = "marginal" | "conditional" | "cluster")`; `plot()` draws the cluster
  frailties or the marginal and conditional survival curves.
* **`time_effects()`**: for a `cox()`, `csc()` or `fg()` model, tests every term for a
  time-varying effect (Grambsch-Therneau score test, Holm-adjusted), compares forms of the change
  (constant, log-linear, a step at a change point chosen by profile likelihood, a natural spline
  in log time, or your own functions of time) by AIC or BIC and likelihood ratio tests, refits the
  model with the chosen forms on follow-up split at every event time, and reports the hazard ratio
  (cause-specific or subdistribution) at chosen times with a reading in plain words. `fix` imposes
  forms; `bootstrap` repeats the whole procedure for intervals and selection frequencies that
  include the choice. `plot()`, `predict()` (survival or cumulative incidence with the
  time-varying effects), `as.data.frame()` and an HTML `report()`.
* **`adjusted_risk()`**: adjusted absolute risks and causal contrasts between treatments, by
  standardisation of a fitted `cox()`, `fg()`, `csc()`, `directcif()`, `parsurv()`, `cure()` or
  `time_effects()` model (the g-formula) and/or by inverse probability of treatment weighting
  (weighted Kaplan-Meier or Aalen-Johansen with a logistic or multinomial treatment model), with
  risk differences and ratios at chosen times, curves, bootstrap intervals in which the models are
  refitted, balance (standardised mean differences) and weight diagnostics, a reading in plain
  words, `plot()` and an HTML `report()`.
* **`model_scan()`**: fits every model of the package that suits the data (one event type or
  competing risks; cure models when the Kaplan-Meier curve levels off) and compares them on
  criteria valid for the comparison: the cross-validated integrated Brier score, IPA, AUC and
  calibration error for all models, with the models within one standard error of the best
  grouped at rank 1; AIC only among the models with a full likelihood of the same data; and
  checks of every model (convergence, proportional hazards, incidences adding up to more than
  one, distance from the non-parametric estimate). `goal = "effect"` adds the effects of the
  covariates in every model side by side. `plot()` draws the ranking, the fit, the prediction
  error over time and the calibration; `report()` writes a self-contained HTML report with a
  methods paragraph and references.

## One numerical core for every front end

* All numerical work now runs in the C++ core, including what was computed in R until now:
  normal and chi-square distributions, gamma quantiles and sample quantiles (identical to
  `stats::quantile` types 1 and 7), every confidence interval, Nelson-Aalen and Kaplan-Meier limits,
  frailty summaries and the half chi-square test, the propensity model, weights, balance and
  weighted cumulative incidence of `adjusted_risk()`, the summaries, test and bootstrap of
  `turnbull()`, the prediction measures and the one-standard-error ranking of `model_scan()` and
  `cv_compare()`, the tests of proportional hazards with Holm adjustment, the splitting of
  follow-up, the time functions (including the natural spline basis, identical to `splines::ns`),
  the effects and predictions of `time_effects()`, the Fine-Gray data with delayed entry, the
  merging of tied times, the robust variance, the residuals of parametric and cure models, the
  covariance of the Fine-Gray bootstrap, the bootstrap summaries of `cif()`, the smoother of
  `plot(ph_test())` and log-scale limits of positive predictions. The results are those of the previous R code to
  rounding error (tested in `tests/testthat/test-core-parity.R`), and a Python front end calls the
  same code.
* The small computations on results moved to the core as well: Wald tables, standard errors,
  AIC, BIC and likelihood ratio tests, survival predictions of Cox models (also with strata) and the
  linear predictor, the effects of `tt()` terms, Cox residuals, scaled Schoenfeld residuals, the
  curves of the diagnostic plots, frailty summaries, contrasts of `adjusted_risk()`, the averages,
  stacked curves and summaries of `cif()`, `model_scan()` and the plots, the default time grids
  (`seq()` and `pretty()` as R computes them) and `signif()` and `round()` of displayed values. What
  remains in R computes no result: model frames, counting for printouts, validation, printing and
  plot layout (`dev/ARCHITECTURE.md`).
* Covariates on very large or very small scales (income in rials, time in seconds) no longer
  harm convergence: `cox()`, `fg()`, `csc()`, `parsurv()` and `cure()` scale every covariate
  internally by a power of two and return the results on the original scale. The scaling is exact,
  so fits of covariates on an ordinary scale do not change.
* A covariate that is constant in the data or a linear combination of the others (`x2 = 2 * x1`)
  now stops the fit with a message that names it, instead of a fit that does not converge.
* Every random draw (bootstrap resamples, permutations, cross-validation folds) is made by R's own
  generator: the C++ core takes its indices from `R_unif_index()`, as `sample.int()` does, so
  `RNGkind()` and `set.seed()` govern them. A bootstrap resample is exactly
  `sample.int(n, n, replace = TRUE)`, and the folds of a stratum are `sample(rep_len(1:folds, m))`.
  `seed` keeps its default (`1L`): a number gives the same result on every call and leaves the
  random numbers of the session as they were. New: `seed = NULL` takes the seed from the session
  (one draw), so that `set.seed()` before the call reproduces the result. The core keeps a
  seeded generator of its own (splitmix64) for front ends that install none. Fold assignments and
  the bootstraps of `cif()`, `compare_models()` and `turnbull()` differ from those of 1.0.0 for the
  same seed.
* The C API is checked under AddressSanitizer, UndefinedBehaviorSanitizer and valgrind by
  `validation/memcheck/memcheck_capi.cpp` and the new `memcheck_support.cpp`.

## Improvements to existing functions

* **Random numbers and seeds (numerical change).** The functions that resample (`adjusted_risk()`,
  `cif_data()`, `cif_plot()`, `fg(variance = "bootstrap")`, `compare_models()`, `cv_compare()`,
  `model_scan()`, `time_effects(bootstrap = )` and `turnbull()`) no longer use the hidden default
  `seed = 1L`: the default is now `seed = NULL`, which takes the seed from the session's random
  numbers, so `set.seed()` before the call governs the result and calls without it differ from run
  to run, as in the rest of R. Nothing is drawn from the session's generator by a call that needs no
  random numbers. To reproduce an earlier result, pass `seed = 1`. The new argument `rng` chooses the
  generator: `"R"` (default; R's own generator, as before) or `"core"`, the generator of the C++ core,
  which needs a whole-number `seed`, leaves R's generator untouched and gives the same draws as the
  Python package. `model_scan()` records the choice in `x@rng`.
* `time_effects()` is faster, with identical results: the design of the split data (the products
  of the covariates with the time functions) is built in one call of the compiled core instead of
  one call per column, the comparison and effect tables are built once instead of row by row, and
  the bootstrap refits no longer compute the effect curves used only for plots.
* Confidence intervals of cumulative incidences (`aj()`, `predict()` and `cif_data()` of the
  regression models) are computed about three times faster: `F^a` as `exp(a log F)` with one
  logarithm per point (the same limits up to rounding, below 1e-12 relative). `aj()` no longer
  applies the rounding rule for tied times a second time in Gray's test (the times from `Event()`
  have it already, and with `Event(..., timefix = FALSE)` it is now skipped there too, as asked).
  The table of Gray's tests is built once, and groups that are already factors without unused
  levels are not rebuilt (also in `km()`, `logrank_test()` and `gray_test()`).
* `parsurv()` with an `Interval()` outcome fits the model without covariates first (its
  log-likelihood is reported anyway), from a closed-form start computed by the C++ core, and starts
  the full model from it with all coefficients 0. The fits of the models to the midpoints of the
  intervals, formerly the starts, are now only a fallback when a fit does not converge. Same
  estimates; two fits less.
* The likelihood of `parsurv()` (Royston-Parmar and piecewise exponential baselines, and every
  family with `Interval()` outcomes) no longer allocates memory for every subject at every
  evaluation: 15-20% faster with identical results.
* `directcif(estimation = "weighted")`: new argument `variance`. The default, `"ipcw"`, is a
  sandwich variance that includes the effect of estimating the censoring distribution (the exact
  influence of each subject with the Kaplan-Meier estimate recomputed; the discrete form of the
  Fine-Gray correction term). `"robust"` gives the previous standard errors (censoring
  distribution treated as known), `"model"` the inverse information. The correction mostly
  shrinks the standard errors of the baseline parameters and of the predicted incidences; for
  the regression coefficients it is usually small. All three matrices are kept in the fit.
* `directcif(estimation = "constrained")` now takes any number of causes. With K >= 3 the
  cause of interest keeps the direct model of Shi, Cheng & Jeong (2013) and the remaining
  long-run risk is shared among the competing causes by a multinomial logit with covariates
  (`share_` coefficients, odds ratios of one competing cause against the first); the long-term
  incidences add up to one for every covariate value. `cond` may give one distribution per
  competing cause. K = 2 is unchanged.
* `directcif(estimation = "constrained")`: new arguments `timing` and `shape` let covariates change
  *when* the competing events occur, not only how many there are. `timing = ~ age` makes the time
  distribution G_k of every competing cause an accelerated failure time model,
  G_k(t | z) = G_k0(t exp(-eta_k'z)), so that exp(eta) is a time ratio (`time_` coefficients;
  TR > 1: later events); `shape` lets the shape of G_k depend on covariates as well (`shape_`
  coefficients). A list such as `list("2" = ~ age, "3" = ~ age + sex)` gives each competing cause
  its own covariates. Every G_k(. | z) stays a distribution function, so the long-run incidences
  still add up to one for every covariate value. Works for two causes and for K >= 3, with all four
  forms of G_k, exact gradients and Hessians, and covariates centred internally for a well
  conditioned fit. The model without these covariates is fitted first and the fit with them starts
  from it, so its log-likelihood is never lower; without `timing` and `shape` the results are
  identical, digit for digit, and as fast as before. `print()`, `summary()`, `estimates()`,
  `predict()`, `cif_plot()`, `cif_data()` and `adjusted_risk()` handle the new coefficients.
* `compare_models()`: new argument `constrained`, a list of constrained direct models with options
  that `direct` cannot express (`timing`, `shape`, one `cond` per cause), cross-validated with the
  same folds and with comparable AIC. Constrained models are no longer limited to two causes: with
  three or more causes they are fitted by `directcif()` (and the default set includes one).
* `model_scan()`: for competing risks, the candidates (`depth = "standard"` and `"full"`) include
  the constrained model with time ratios of the competing causes for all covariates.
* Shared frailty in the other functions: `adjusted_risk()` standardises a `cox()` or `parsurv()`
  model with `+ frailty(id)` with the frailty integrated out (marginal risks) and resamples whole
  clusters in the bootstrap (a cluster drawn twice enters the refit as two clusters);
  `model_scan()` takes `+ frailty(id)` for one event type (Cox and parametric frailty models, and
  Cox, Weibull and cure models with the clusters ignored, in folds of whole clusters);
  `cv_compare()` takes it too (folds of whole clusters) and now scores `cox()`, `parsurv()` and
  `cure()` fits for one event type directly; `compare_models()` points to these two.
* The C API of the non-parametric estimators (Kaplan-Meier, Nelson-Aalen, RMST, Aalen-Johansen)
  refuses negative times and weights, as its documentation says (R already did).
* `ph_test()` and `model_scan()` point to `time_effects()` when a covariate fails the test of
  proportional hazards.
* Functions that need exact times (Kaplan-Meier, Cox, Fine-Gray, residuals, prediction metrics,
  `adjusted_risk()`) stop with a message that points to the functions for interval-censored data;
  `frailty()` in other functions, or with delayed entry, weights, `strata()`, `cluster()` or
  `tt()`, stops with a clear message.

## Documentation and validation

* Validation report: the section on which package reached the higher log-likelihood leaves out
  the log-normal and log-logistic frailty models of `parfm`, which put the covariates on the hazard
  while `parsurv()` uses them as AFT models; their likelihoods belong to different models.
* New help pages `?Interval`, `?turnbull`, `?frailty`, `?time_effects`, `?adjusted_risk` and
  `?model_scan`; sections on interval-censored data in `?parsurv` and `?directcif`; `?cox` lists
  `frailty()`.
* Vignettes: new sections on time-varying effects, adjusted risks, interval-censored data and
  shared frailty (survival analysis), on `time_effects()`, adjusted cumulative incidence and
  interval-censored competing risks (competing risks), and updated tables of measures, validation
  and speed.
* The validation suite (`validation/` in the repository) now covers the new methods: accuracy
  against `survival::coxph(tt = )`, `riskRegression::ate`, `icenReg`, `interval`,
  `survival::survreg(interval2)`, `flexsurv`, `frailtyEM` and `parfm`; speed; and Monte Carlo
  scenarios for interval-censored Weibull regression and shared gamma frailty. Short check
  scripts `validation/check_time_effects.R`, `check_interval.R` and `check_frailty.R`.

# SurvX 1.0.0

First public version.

* Six vignettes: getting started, survival analysis with one event, competing risks, parametric
  and cure models, interpreting and reporting results, and validation.
* New title and description; lifecycle stable.

* `cox()`: time-varying coefficients with `tt()` terms and the new argument `tt`, a function of
  time: `cox(Event(time, status) ~ x + tt(x), data, tt = function(t) log(t))` fits
  log HR(t) = b + g x log(t). Rows are split at the event times, which reproduces
  `survival::coxph(tt = )` (checked with Efron and Breslow ties and with strata); delayed entry and
  `cluster()` work as in other Cox fits.
  The print shows the hazard ratio at the quartiles of the event times, and the new function
  `tt_effect(fit, times)` gives it, with confidence intervals, at any times.
* `fg()`: `variance = "bootstrap"` (with `B` and `seed`) estimates the variance from bootstrap
  samples of the subjects, so that the estimation of the censoring and truncation weights is taken
  into account. With delayed entry the robust variance treats the Geskus weights as known and was
  5-11% too small in the Monte Carlo study; the print of such fits now says so and points to the
  bootstrap.
* Bootstrap intervals of `cif_plot()` and `cif_data()` no longer change the random number stream of
  the session.
* `Event()` gains `timefix = TRUE`: times (and entry times) that differ only by floating-point
  rounding are treated as tied, with the rule of `survival::aeqSurv()` used by `coxph()`,
  `survfit()` and `survdiff()`. Before, such near-ties (a few per 10000 computed times) were kept
  apart, and results could differ slightly from survival on large data sets.
  `Event(..., timefix = FALSE)` keeps the times as they are, as cmprsk and prodlim do.
  `logrank_test()` and `gray_test()` gain the same argument.
* All help pages rewritten: when to use the function and what to use instead,
  every argument with its default, the model, how to interpret and report the estimates, the
  assumptions and how to check them, messages and their remedies, the agreement with reference
  packages, and references grouped by what they are used for.
* New help page `?SurvX` with a table from research questions to functions.
* Compatibility with S7 1.0.0: the property holding the call of a fit is now `model_call` (S7 1.0.0
  does not keep a property named `call`, which broke `update()` and `getCall()`), and the package
  calls `S7_on_build()` when it is built, as S7 1.0.0 requires for methods of generics from other
  packages. `getCall(fit)` and `update(fit, ...)` work as before.

# SurvX 0.9.1

* The S3 class of `Event()` objects is now `"SurvXEvent"`: the former name `"Event"` was also used
  by timereg (loaded by riskRegression), whose `[` method then replaced SurvX's. `Event()` itself is
  unchanged.
* Cox residuals with Efron ties now follow the Efron form exactly, as in survival: a subject who
  fails at a tied time contributes the Efron-weighted hazard increments to its martingale residual,
  and Schoenfeld residuals use the risk-set mean averaged over the Efron terms (computed in the C++
  core). The martingale residuals of an Efron fit sum to zero. Before, the Breslow form was used for
  both, which differed from survival when event times were tied.
* `parsurv()`, `csc(baseline = )` and `cure()` report a fit with non-finite estimates or standard
  errors as not converged (with the warning in the printed output) instead of returning them silently.
* `directcif(estimation = "weighted")` is much faster, with identical results. The baseline
  quantities at the censoring support points are computed once per iteration instead of once per
  (subject, support point) pair, and the competing-event terms use closed-form derivatives. With the
  PH link (the default) the sums over the censoring distribution become suffix sums, so a fit is
  linear in the sample size: n = 10000 takes about 0.1 s instead of 31 s. Other links remain
  proportional to (competing events x support points) but are about 10 times faster. The new code
  also evaluates log{1 - F} directly, so it no longer rejects parameter values where F rounds to 1.
  Checked against the previous implementation (log-likelihood, score and information to 1e-9) for
  every baseline and link.
* `ph_test(transform = "rank")` now ranks each event time among all observed times, censored
  included, as `survival::cox.zph` does since version 3.0; before, the rank was taken among the event
  times only, and the test statistic differed slightly from `cox.zph`. The other transforms were
  already identical to `cox.zph`.
* `fg()`: the robust (Fine-Gray) variance now treats a censoring time tied with event times exactly
  as `cmprsk::crr` does: the censoring-correction term q(u) includes events of interest at u and
  excludes competing events at u. Estimates were already identical; standard errors could differ by
  up to a few per cent on data with many ties and are now identical to `crr` (checked against a
  line-by-line port of crr's variance routine).
* New validation suite in `validation/` (not part of the package build): accuracy against survival,
  cmprsk, riskRegression, flexsurv, flexsurvcure, survRM2 and timeROC; speed; a Monte Carlo study of
  bias, standard errors and coverage for every model; stability and invariance checks. One run
  writes all results to one text file and all figures to one PDF.

# SurvX 0.9.0

* New `cure()`: parametric cure models, **mixture** (Boag 1949; Berkson & Gage 1952; Farewell 1982)
  and **non-mixture / promotion time** (Yakovlev & Tsodikov 1996; Chen, Ibrahim & Sinha 1999), with
  a logistic model for the cured fraction (`cure = ~ covariates`) and any latency distribution of
  `parsurv()` (PH or AFT, splines, piecewise exponential, generalized gamma), with delayed entry.
  Exact derivatives in the C++ core; validated against independent code (log-likelihood and maximum
  to 1e-12) and, in the tests, against `flexsurvcure`. `predict()` gives the population survival,
  hazard, survival of the uncured and the cured fraction with delta-method intervals; `plot()`
  compares the fitted marginal survival with Kaplan-Meier and shows the cured fraction; the print
  reports odds ratios of being cured and latency effects with Reading lines.
* `fg()` accepts delayed entry (`Event(time, status, entry = )`) with the censoring and truncation
  weights of Geskus (2011), fitted as a weighted counting-process Cox model in the extended C++ core;
  agrees with `survival::finegray` + `coxph(cluster = id)`.
* `cif_plot()` and `cif_data()` now work for `csc()` with `strata()` or delayed entry (one curve per
  stratum at typical covariate values; bootstrap that resamples clusters when `cluster()` is given)
  and for `fg()` with delayed entry. The models are refitted in R for the bootstrap.

# SurvX 0.8.0

* `cox()` and `csc()` (Cox baseline) gain the three extensions that make them cover the uses of
  `survival::coxph`:
  * **strata**: `strata(center)` in the formula gives every stratum its own baseline hazard with
    common coefficients (Kalbfleisch & Prentice 2002, Sec. 4.4); `predict()` uses the stratum of
    each row of `newdata`.
  * **(start, stop] data**: `Event(stop, status, entry = start)` gives delayed entry and
    time-varying covariates in the counting-process form of Andersen & Gill (1982).
  * **robust variance**: `cluster(id)` in the formula, or `robust = TRUE`, gives the sandwich
    variance of Lin & Wei (1989) from score residuals in the Efron or Breslow form; the model-based
    variance stays in `x@vcov_model`.
  All three are implemented in the C++ core (one scan of the risk sets per evaluation) and checked
  against an independent brute-force implementation to 1e-12, and in the tests against
  `survival::coxph` (coefficients, model-based and robust variances, log-likelihood, predicted
  survival, martingale residuals) and `survival::cox.zph`.
* `residuals()` and `ph_test()` handle strata and (start, stop] data.
* The printed output states the strata, the interval form of the data and the kind of standard
  errors, and the Methods line cites the corresponding sources.
* `strata()` and `cluster()` are read by SurvX itself, so they need neither survival nor any other
  package, and they are refused with a clear message by the functions that do not support them
  (`fg()`, `directcif()`, parametric `csc()`).
* `cif_plot()` and `cif_data()` are not yet available for `csc()` fits with strata or delayed
  entry; `predict()` gives their cumulative incidence.

# SurvX 0.7.0

* `parsurv()` and `csc(baseline = )` gain `"gengamma"`, the generalized gamma distribution
  (Prentice 1974; the parametrisation of `flexsurv`), AFT, with delayed entry. It nests the
  log-normal (Q = 0), Weibull (Q = 1) and gamma (Q = sigma) distributions, so the estimate of Q
  helps to choose among them. The log density is computed without cancellation near Q = 0 and the
  survivor function switches from the incomplete gamma function to numerical integration of the
  density for |Q| < 0.01, so the likelihood is smooth across the log-normal limit. Validated against
  independent high-precision code and, in the tests, `flexsurv::flexsurvreg(dist = "gengamma")`.
* New `residuals()` methods for `cox()`, `csc()` and `parsurv()` fits: martingale, deviance and
  Cox-Snell residuals, and for Cox models Schoenfeld and scaled Schoenfeld residuals. Agree with
  `survival` (Breslow).
* New `ph_test()`: the score test of proportional hazards of Grambsch and Therneau (1994) for every
  covariate and globally, in the exact form of `survival::cox.zph` (>= 3.0), with time scales
  `"km"`, `"rank"`, `"identity"` and `"log"`; works for every cause of a cause-specific Cox model.
  The print gives a Reading line; `plot()` shows the scaled Schoenfeld residuals with a natural
  spline smooth and its confidence band (estimate of beta(t)).
* New `dist_plot()`: linearising plots of the Nelson-Aalen estimate for the exponential, Weibull,
  log-normal and log-logistic distributions, by group; with a fitted model, the Cox-Snell residual
  plot.
* Printed output of `cox()`, `fg()`, `csc()` and `directcif()` now has the same layout as the
  parametric models: Reading lines that state each effect with p < 0.05 in words on its own scale
  (rate for HR and csHR, cumulative incidence for sHR, odds of having had the event for OR), and a
  Fit line (log-likelihood, AIC, and for Cox models the likelihood ratio test against no
  covariates).
* Every result names its scientific sources. The printed output of every model, estimate, test and
  comparison ends with a "Methods:" line (for example "Cox (1972); Efron (1977); Breslow (1974)"),
  which depends on the options actually used (ties, estimation method, baseline, delayed entry).
  The new `sx_references(fit)` prints the full references behind a fitted object, and
  `sx_references("brier_score")` those of a function. Every help page has a References section;
  `predict()`, `estimates()` and the generic methods (AIC, BIC, confint) gained theirs.
* `ph_test()` returns an S7 object (`PHTest`, with `print`, `plot` and `as.data.frame`; all tests
  in `x@table`), like every other result of the package.
* `plot()` now works for parametric fits: survival curves for `parsurv()`, cumulative incidence
  curves for `csc(baseline = )`; `logLik()`, `AIC()` and `BIC()` work for cause-specific Cox models
  (the sum of the log partial likelihoods of the causes).
* New test file of all generic functions (print, summary, plot, coef, vcov, confint, logLik, AIC,
  BIC, nobs, formula, getCall, terms, model.matrix, update, predict, residuals, as.data.frame) on
  every class, run on all platforms including R-devel.
* `splines` (base R) moves from Imports to Suggests: the smooth of `plot(ph_test())` is computed by the core.

# SurvX 0.6.1

* `parsurv()` and `csc(baseline = )` gain two baselines: `"rp"`, the flexible parametric model of
  Royston and Parmar (restricted cubic spline on the log cumulative hazard, the basis of
  `flexsurv::flexsurvspline`; `df` or `knots`), and `"pwexp"`, the piecewise exponential model
  (`cuts`). Analytic gradient and Hessian; validated against independent code of the likelihoods and,
  in the tests, against `flexsurv::flexsurvspline` and a Poisson GLM on split data. The cumulative
  incidence of a piecewise exponential cause is integrated exactly up to its cut points.
* `compare_models()` gains `hazard`: parametric cause-specific hazard models, e.g.
  `hazard = list("weibull", "lognormal", c("rp", 4))`, are cross-validated with the same folds as the
  direct, Fine-Gray and Cox models, and their AIC is shown beside that of the joint and constrained
  direct models (all are full likelihoods of the same data).
* `cv_compare()` reports log-likelihood and AIC for parametric fits; internally `compare_models()` and
  `cv_compare()` share one cross-validation routine.
* (The generalized gamma distribution followed in 0.7.0.)

# SurvX 0.6.0

* New `parsurv()`: parametric survival regression with exponential, Weibull, Gompertz, log-normal and
  log-logistic distributions, as proportional hazards (PH) or accelerated failure time (AFT) models,
  with delayed entry. Exact (analytic) gradient and Hessian in C++; validated against
  `survival::survreg` and `flexsurv::flexsurvreg`. `predict()` gives survival, hazard, cumulative
  hazard, quantiles (e.g. the median) and restricted mean survival time, with delta-method standard
  errors and limits, for given covariate values or averaged over the sample.
* `csc()` gains `baseline`: with a parametric distribution every cause gets a parametric hazard model
  and the cumulative incidence is computed from the hazards by numerical integration, with
  delta-method bands; coherent by construction. Works in `cif_plot()`, `cif_data()`, `cv_compare()`,
  `AIC()` and the new `hazard_plot()`.
* New `hazard_np()`: Nelson-Aalen cumulative hazard and kernel-smoothed hazard (Epanechnikov kernel
  with the boundary kernels of Mueller and Wang; bandwidth by the least-squares cross-validation of
  Patil, taking the largest local minimum as recommended by Hall and Marron), by group and cause, with
  delayed entry. The smoothed hazard is shown only where at least max(10, 10% of the initial risk
  set) subjects are at risk.
* New `hazard_plot()`: fitted hazard, cumulative hazard or survival of parametric models with
  confidence bands and the non-parametric estimate as reference, to check the chosen distribution.
* `Event()` gains `entry` for delayed entry (left truncation). Functions that do not support it yet
  stop with a clear message.
* Output of the new models: effects on the ratio scale, a plain-language reading of every effect with
  p < 0.05 ("x (per one-unit increase): 12% lower rate of the event (HR 0.88, 95% CI ...)"), the
  baseline distribution on its natural scale in `summary()`, AIC, BIC and the likelihood ratio test.

# SurvX 0.5.4

* Test suite with testthat (`tests/testthat/`), replacing `tests/smoke.R`. It checks the estimators
  against survival, cmprsk and riskRegression when these are installed (Kaplan-Meier, Greenwood
  standard errors, log-rank and Gray tests, Aalen-Johansen, Cox, Fine-Gray, cause-specific Cox,
  Brier score and time-dependent AUC), the direct models against independent R code of the published
  likelihoods (joint, weighted and constrained), and every print, summary, predict and plot method.
  Run it with `devtools::test()` or as part of `R CMD check`.
* New vignette "Getting started with SurvX" (`vignette("SurvX")`): a complete competing risks
  analysis from the Aalen-Johansen estimator to cross-validated model comparison and the coherence check.
* New benchmark script `inst/benchmark/benchmark_SurvX.R`: accuracy (coefficients, standard
  errors, predicted CIFs, Gray test, Brier score, AUC), stability (convergence, errors and warnings
  with tied times, rare events and a nearly separating covariate) and speed (n = 500 to 50 000) of
  SurvX against cmprsk, survival and riskRegression on the same simulated data.
* The GitHub checks install pandoc, which the vignette needs.
* `R CMD check` notes removed: global variables of the ggplot2 layers declared, `utils` imported,
  an example line of `directcif()` shortened.

# SurvX 0.5.3

* `cif_plot()`: when several models are compared at one covariate profile (for example
  `type = "marginal", reference = TRUE`), the curves are labelled by the model names only; the long
  labels "model: average over the sample" no longer overflow the legend.
* Without grouping variables the single group is called "All patients" (was "all"); the top band of
  the stacked layout is labelled "no event yet" (was "event-free").

# SurvX 0.5.2

* New simulation study in `inst/simulations/`, replacing `direct_vs_finegray.R`. It has a shared engine (`sim_core.R`) and
  two studies: published models only (`sim_published_models.R`) and published models plus the SurvX
  extensions (`sim_survx_models.R`). The study covers eight scenarios, from proportional subdistribution
  hazards to a strongly waning effect, plus two scenarios unfavourable to the direct models. It uses
  paired Monte Carlo comparisons with Fine-Gray, parallel computing with per-replication seeds, and
  resumable runs. BMC-format figures and LaTeX tables come from `sim_figures.R`.

# SurvX 0.5.1

* Long titles ran off the page because `mtext()` in the outer margin ignores `par("cex")`: the title
  was measured at 0.85 x 1.1 but drawn at 1.1. Titles and captions are now drawn at exactly the size
  at which they are measured (checked against the Helvetica font metrics: the test title is 8.6
  inches wide at the default size, the page 10 inches).
* The validation script writes the package version on the first page of the PDF and in the first
  line of the output file.

# SurvX 0.5.0 (first public development version)

* README rewritten for GitHub: every function with its method and references, interpretation of
  the effects, plots, validation results, methods original to the package.
* `inst/CITATION`, GitHub Actions workflow for `R CMD check` on Linux, macOS and Windows.
* `cif_plot()`: values written by `mark.times` are stacked when several curves are drawn, so they no
  longer overlap; the note "sum of the risks > 1" of the stacked layout is drawn inside the panel
  so it does not collide with the panel title.

# SurvX 0.4.4

* Titles are measured in bold, the font they are drawn in, so a long title is wrapped instead of
  running off the page (0.4.3 measured them in the plain font, about 8% narrower); the `km()` plot
  wraps its title too.
* Maintainer: Habib Ezzatabadipour.

# SurvX 0.4.3

* All plots get a `cex` argument (size of all text); the default is now 0.85 instead of 1.
* Text widths are measured with the font metrics of the device instead of being estimated from
  the number of characters; titles, captions and the axis title of the comparison plot are wrapped
  so that they fit. ggplot2 titles are wrapped to the width of the open device.
* The check script stops with a clear message when an older SurvX is loaded.

# SurvX 0.4.2

* Plot titles and captions are wrapped to the width of the device (base graphics) or to about 100
  characters (ggplot2), so long covariate descriptions no longer run off the page; ggplot2 titles
  start at the left edge of the whole figure.
* `plot()` of a model comparison: labels written once at the left with their width measured, so
  neither the model names nor the axis title are cut; same model order in every panel, best model
  highlighted, dashed line at IPA = 0, new arguments `times`, `highlight`, `reference`, `col`, `main`.
* ggplot2 stacked layout: same stacking as the base engine (cause 1 at the bottom), stairs for step
  curves, running sum capped at 1 with a note when the risks add up to more than 1.
* `cif_data(type = "unadjusted")` for a cause-specific Cox fit now uses Breslow increments and the
  product-limit survival, so it is exactly the Aalen-Johansen estimate also with tied times
  (0.4.1 differed by up to 0.0014 on mgus2 because of Efron ties).

# SurvX 0.4.1

* `cif_plot()` and `cif_data()`: cumulative incidence curves of every cause for one model or a
  comparison of models (direct, Fine-Gray, cause-specific Cox, Aalen-Johansen), at given covariate
  values, at typical values (mean of numeric, most frequent level of categorical covariates), as the
  average over the sample, or from the models fitted without covariates. Pointwise confidence bands
  by the delta method (direct models, Aalen-Johansen) and by the bootstrap of the subjects (Fine-Gray,
  cause-specific Cox), computed in the C++ core. Layouts: one panel per cause, all causes in one
  panel, or stacked. Number at risk, legend, caption, bands, marked times, percent axis and grid can
  each be switched on or off. Base graphics, or ggplot2 with `engine = "ggplot2"` and `autoplot()`.
* `plot()` of `directcif()`, `fg()`, `csc()` and `aj()` fits is now `cif_plot()`; `plot()` of `km()`
  fits gains the number at risk, censoring marks and the same options.
* The printed long-run risk of direct models is given at typical covariate values (previously at the
  mean of the design matrix).

# SurvX 0.4.0

* New output layer for all models: readable reports from `print()` and `summary()` (effects with
  confidence intervals, factor levels against their reference, long-run risk of direct models,
  warnings in plain words), `estimates()`, `confint()`, confidence bands in `plot()`, ranked tables
  for `compare_models()`, and the S3 generics `formula`, `terms`, `model.matrix`, `getCall`,
  `update` and `as.data.frame`.
* `km()` and `aj()` gain confidence intervals (log scale for survival, complementary log-log for the
  cumulative incidence), the median survival time with its limits and numbers at risk in `summary()`.
* `summary()` of `km()` and `aj()` fits now returns an object; the tables are in `@tables`.

# SurvX 0.3.1

* `compare_models()` fits, cross-validates and scores weighted and constrained direct models in the C++ core.

# SurvX 0.3.0

* `directcif(estimation = "weighted")`: weighted likelihood for one cause with censoring weights.
* `directcif(estimation = "constrained")`: the model of Shi, Cheng and Jeong (2013).
* `cv_compare()` for any list of models.

# SurvX 0.2.1

* First version with the R interface: Kaplan-Meier, Aalen-Johansen, log-rank and Gray tests, Cox,
  cause-specific Cox, Fine-Gray, direct parametric models with eight baselines, prediction measures.
* `sim_surv()` (stage SIM2, slice 2): `censoring` accepts the mechanisms `cens_administrative()`, `cens_exponential()`, `cens_weibull()`, `cens_uniform()`, `cens_dependent()` (covariate-dependent) or a function of `n`, alone or in a list in which the earliest censoring time wins (core `sc_sim_censor`, `sc_sim_apply_censor`); the single specification list of the previous version is unchanged. The arguments `censoring` and `tau` now have their entries in the help page. No numerical change of existing functions.


## adjusted_risk(): one warning for a capped incidence (2026-12-22)

* `adjusted_risk()` no longer repeats the warning of `predict()` that incidences of the causes together passed 1 (for the grid of the plotted curve,
  once for the estimate and once per bootstrap); it reports once whether the cap touches the requested `times` or only the late end of the curve.
* Speed (no numerical change, same products in the same order): the Hessian accumulation of the parametric models uses contiguous rows; log-normal AFT with 50 covariates is 1.3 times faster than `survreg`.
