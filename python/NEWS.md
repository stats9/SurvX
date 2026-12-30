# survx (Python) NEWS

Project rules: a change of numerical results needs an explicit "numerical change" line here and in `r/NEWS.md`.
The Python package is a complete port of the R package (ADR-009); entries below record what
changed in the shared core and in the Python formula layer, and what the port must still follow from R.

# survx 1.4.0

* `model_scan()`: the column `checks` tests proportional subdistribution hazards of the Fine-Gray models too (`ph_test()`), and says "constant effects not tested" for the models whose assumption of effects that are constant over time is not
  tested here (parametric, cure, frailty, direct and penalised models). Such models had "ok" before, which could be read as a passed test.
* `model_guide()`:
  * Correction: for covariates without proportional hazards the proposed call `parsurv(..., anc={"shape": ...})` stopped with an error for every baseline except Weibull and Gompertz. The parameter now fits the baseline (`shape`, `scale` or
    `gamma1`), and without a chosen family the call is a Royston-Parmar spline.
  * With one event type, `goal="prediction"` and numeric covariates without proportional hazards, `parsurv()` with effects that change over time is recommended and `cox()` is the alternative, because a Cox model with `tt()` has no
    `predict()`. `compare=True` includes this model.
* A model that did not converge gives a warning when something is computed from it: `predict()`, `plot()`, `simulate()`, `adjusted_risk()`, `assess()`, `cif_data()`, `cif_plot()`, `cif_coherent()`, `cindex()`, `decision_curve()`,
  `hazard_plot()`, `predictive_bound()`, `roc_curve()`, `term_value()` and `tt_effect()`. The warning comes once for each call and names the model in a list.
* `predictive_bound()`: a warning says what the level rests on when `fit` is also the outcome model (`method="aipcw"` or `"cor"` without `incidence`), because the function cannot see in which population `fit` was developed.
  `incidence=fit` states that it is the population of the calibration data: same result, no warning.
* No numerical result changed.

# survx 1.3.0

* Less computing time for large data; the results are equal to those of the former version up to rounding (relative differences below 1e-11). Times before and now on one computer, measured with the R package, which has the same core:
  * `fg(censoring="~ x")`: 32,000 subjects, 9.4 s and 0.06 s for a binary covariate of the censoring model, 9.4 s and 0.4 s for a continuous one. Subjects with the same censoring covariates are taken together, and the pairs of
    subject and event time are no longer kept in memory.
  * `directcif(estimation="weighted")` with the links `"PO"` and `"GOR"`: 16,000 subjects, 2.8 s and 0.11 s, 4.9 s and 0.20 s, the variance with the censoring term included. The time is linear in the number of subjects, except for
    spline baselines and for weights from a model of the censoring time, which take as long as before.
  * `predict()` of a Cox `csc()` model: 50,000 subjects at two times, 0.5 s and 0.06 s; 4000 subjects at 50 times, 27 ms and 12 ms. `adjusted_risk()` with 100 bootstrap samples,
    4000 subjects: 5.1 s and 2.9 s.
  * `compare_models()`: five folds, 16,000 subjects, 15.5 s and 3.9 s.
* `import survx` takes about 0.01 s after NumPy instead of 0.7 s: a function or class is loaded when it is used for the first time. All names are available as before (`survx.cox`, `from survx import cox`, `from survx import *`, `dir(survx)`).
* The version number is the same as that of the R package from now on.

# survx 1.2.0

* `predictive_bound(incidence=)`: a second model of the cumulative incidence, fitted in the population of the calibration data, for bounds of a model that was developed in another population. The model given as `fit` then only
  defines the bounds, and the augmented method keeps its level when either the censoring model or this local outcome model is correct. Without the argument nothing changes.

# survx 1.1.0

* `cifreg_binom(exposure=)`: joint model of the cumulative incidences of all causes (Tanaka and Scheike 2026) with one effect of an exposure on every cause: risk ratio, odds ratio or subdistribution hazard ratio
  (`effect`), also different for the causes. Any number of causes and of exposure levels, effect modifiers (`modifiers`), one or several times with effects common to the times (`constant=True`) or separate with Wald tests of their
  equality; case weights, clusters and all censoring models. The fitted risks of the causes add up to less than 1. `cifmodeling::polyreg()` of R, 978 subjects: 4.4 s, here 0.01 s.
* `cifreg_binom(link="log")`: risk ratios for the model of one cause.
* `adjusted_risk()` takes models of `cifreg_binom()`: standardised risks at the times of the fit with standard errors from the influence function, without a bootstrap (`B=0`; all subjects, the treated or the controls), equal to
  `mets::binregG()` of R; also for the joint model of all causes. The figure shows points with intervals.
* `sim_study()`: `targets="cif"` with `cifreg_binom()` or `pseudo_glm()` gave an empty table without a message; the risks at the times of the fit are compared with the truth now. A method that gives none of the targets, and a
  target that no method gives, are told in a warning; a study in which no method gives any target stops before the first replicate. A model of one cause is compared with the truth of its own `cause`.
* `sx_model("cifreg_binom")` and `sx_model("pseudo_glm")` for `compare_models()` and `model_scan()`: fitted at the times of the comparison. `model_scan()` scores them at the requested times, without an integrated score or a rank.
* `model_guide()`: with competing events, the risk asked and the effect as the aim, `cifreg_binom()` comes first when subdistribution hazards are not proportional, with a categorical variable as `exposure`; a note
  tells for how many subjects separate `fg()` models of all causes give incidences that add up to more than 1.
* **Numerical change** `directcif(estimation="constrained")` without `cond`: the time to a competing event has a Weibull distribution; before, it had the modified logistic distribution, which has no maximum of the likelihood when the timing is
  close to exponential. `cond="logistic"` gives the former results. Calls that name `cond` and the other estimators do not change.
* `directcif()` takes less time for large data, with the same results up to rounding: 20,000 subjects, two causes and two covariates: `estimation="weighted"` 0.1 s instead of 0.5 s (spline baseline: 0.1 s instead of 1.4 s), `"joint"` and
  `"constrained"` about two thirds of the time. The variance with the censoring term under the proportional subdistribution hazards link is computed in a time that is linear in the number of subjects. New argument
  `threads` (default 2) for more than 2048 subjects; the results do not depend on it.
* `directcif(estimation="constrained")`: when a fit with `cond="logistic"` does not converge because the timing of a competing cause is close to exponential, the printed output names the parameter that runs to
  minus infinity and the family that contains the exponential distribution (`cond="weibull"`).
* On Windows the last digit of functions with `threads` could depend on the number of threads, since a new thread does not take over the floating-point settings of Python;
  every thread now works with the settings of the calling thread.
* Risks predicted by `csc()` are at most 1: the sum over the event times could pass 1 by rounding (less than 1e-12), and `risk_input()`, `assess()` and `compare_models()` then refused the prediction.
* `sim_surv(truth_at=)` takes any number of rows; more than 50 were refused with the message that `truth_at` was needed. Only the default, the distinct rows of the data, is limited to 50.
- `cox()`, `csc()` and `fg()`, also with `frailty()`, and the landmark supermodels fit a model that consists of `offset()` (or `cause_offset`) alone, for example `~ offset(lp)` with the linear predictor of a published model: only the baseline (and the frailty variance) is estimated, and predictions, standard errors, figures, residuals, `anova()`, `assess()`, `compare_models()`, `model_scan()`, `term_value()` and `adjusted_risk()` work as for other models. Such calls were refused before. `ph_test()` and `time_effects()` need covariates and say so.
- `landmark(model="csc")` takes `offset()`, and `predictive_bound()` takes a model with `offset()`. The printed frailty models of `cox()` and `fg()` show the offset.
- The help of `calibration()` states how the interval of the observed/expected ratio behaves.

# survx 1.0.0 (first release)

The comparisons of the README (run `jss2026`) were made with the state before the release, numbered 0.1.0.

## Same results on every processor (2026-12-26)

* **Numerical change** `predict(type="survival", se=True)` and the curves of `parsurv()`, `cure()` and (overall survival) `csc()` with parametric baselines: standard errors at very early times, where the survival probability is close to 1, lost digits (relative error 1e-8 for 1 - S = 3e-6, up to a few percent below 1e-10, other digits
  on other systems); the differences of the delta method are now taken from
  the cumulative hazards or from 1 - S. The cumulative hazard of `cure()` at such times has all digits too. Elsewhere the results agree to about 1e-10. The standard errors of the overall survival of `csc()` take about a quarter of the time.
* On Linux and macOS a library built for processors with a fused multiply-add gave other last digits; for a Cox model without information (one event with one subject at risk) a standard error of 1e8 instead of none. The core is built with `-ffp-contract=off`.
* **Numerical change** `roc_curve(smooth="binormal")`: negative predictive value at the upper end of the curve; deviance residuals next to zero. See `r/NEWS.md`.

## Guides in the package (2026-12-26)

* `guide()` lists the 19 guides, opens one in the browser, or copies it with its data into a folder as a Jupyter notebook. The notebooks, with their results, are part of the installed package (the
  counterpart of the vignettes of R); `docs/build_notebooks.py` makes them from `docs/guides/*.qmd`.
* `help(survx)` describes the package: a first analysis and a table from questions to functions.
* README: installation, quick start, guides, all functions, and comparison tables with other Python packages (`validation/python_oracles/features.py`, `validation/readme_tables.py`).

## Speed of large data, temporary reports (2026-12-25)

* **Numerical change** `ph_test()` with covariates that are nearly the same (two columns that differ by less than about 1e-3 of their size): the global test and the tests of terms with several columns lost digits, down to a wrong
  value (difference 1e-6: 3.49 instead of 4.06 for a Fine-Gray model, 22% wrong for a Cox model). They are now computed in orthogonal covariates with the same span and are right to about 1e-9. Other data: nothing changes.
* `parsurv()`: a fit whose data hold no information (for example interval-censored times whose intervals are all very wide) is marked as not reliable; before, the log-normal model could end as converged with
  standard errors above 1e5. The estimates are the same.
* Documentation in `docs/`: 19 executable guides (the vignettes of the R package for Python; new are the correspondence with lifelines, scikit-survival and R, survival models in scikit-learn pipelines, and the
  validation against other Python packages) and a reference page for every public name, built with Quarto; `tests/test_guides.py` runs all cells of the guides.
* Figures in notebooks: saved with `bbox_inches="tight"`, the default of Jupyter, a figure lost its title and caption and the legend moved over the axis title. Corrected.
* `roc_curve(definition="incident", estimator="local")` takes much less time for large data (8000 subjects: 7 s instead of 6 minutes); the results are the same up to the accuracy of the iteration.
* `assess()`: when the predictions of a model have the wrong shape, the message says that `predict=` takes the function that computes them.
* `aj(test="ks")` names the printed column `95% band of the difference` (before: `95% band`) and explains it in one line. The numbers are the same.
* `report(x)` without `file` writes the report to a temporary file and tells its name; an interactive session shows it at once (R: viewer or browser; Python: browser), and it is deleted when the session
  ends. A report is kept only where `file` names a place; before, a call without `file` stopped.
* `calibration(smoother="none")`: groups, observed/expected and their intervals without the smooth curve, for large data (50000 subjects: about 3 ms instead of 90 ms); ICI, E50 and E90 are missing.
* Faster, with the same results up to rounding: `assess()` with competing risks (time order and null risk computed once), `adjusted_risk(method="ipw")` (one sort for the weighted estimate; the standard errors without clusters no longer depend on the number of times), the curves of the
  pairs of `roc_multiclass()`, `calibration()`, and the ordering of large data in all functions.
* `km()` takes less than half of the time for large data (200000 subjects: 18 ms instead of 50 ms); the estimates are the same, the limits up to rounding (4e-16).
* `aj()` takes less than half of the time for large data (200000 subjects: 33 ms instead of 75 ms); the estimates are the same, the limits up to rounding (6e-15).
* `assess()`, `compare_models()` and `term_value()` no longer warn of predictions in the wrong direction when a model predicts the same for everybody (AUC 0.5 up to rounding).
* **Numerical change** `time_effects()` of an `fg()` fit, and `fg()` with `frailty()` together with `strata()`, `offset()`, `weights` or `censoring_strata`, when times are tied and there is no delayed entry: the
  weights of the subjects with a competing event are now those of Fine and Gray (1999), as in `fg()` itself and in `cmprsk::crr()`; before, the form for delayed entry was used, which differs when times are tied. In the
  MGUS data (times in months) the coefficients change by up to 4e-4 and the chi-square of the screening from 21.14 to 21.16, the value of `ph_test()`. Without ties, and with delayed entry, nothing changes.
* **Numerical change** `turnbull()`: subjects with equal intervals are counted once with their number, which makes the fit and above all the bootstrap much faster (50000 subjects with ties, `B=200`: about 0.2 s
  instead of more than a minute). The iterations add in another order and may stop one or two steps earlier or later; estimates change by less than 1e-8, the tolerance of the convergence criterion.

## Invalid input (2026-12-25)

* Invalid input (every argument of about 150 calls replaced by 27 values without a meaning, `validation/suite/invalid_inputs.R` and `.py`, the same cases in both languages): values that were accepted are refused, and the
  messages name the argument and what is allowed.
* Accepted before and refused now: `cindex(times=0)`; `csc(scale="zzz")` with Cox baselines; `decision_curve()` of models with only one of `time` and `status`; `directcif(constraint=True)` without joint
  estimation; empty `knots` and `cuts`; a `score` of the wrong length in `assess()` when no measure asked for reads it; `fg(max_iter=0)`; `model_guide(cause=0)`; `mark_times` of True and False.
* Messages: a wrong choice is refused as `ties must be one of "efron", "breslow"`; a name that is no column as `time = 'zzz' is not a column of data`; limits of whole numbers (`threads` 1024,
  `df` 10000, `n` 1e8, others 2147483647) are stated instead of an overflow, a lack of memory or a crash; the messages of the group-sequential and adaptive designs, of `gray_test()`, `logrank_test()`,
  `area_test()`, `rmtl_test()` and `report()` name the argument.

## report() of assess(), compare_models() and model_guide() (2026-12-25)

* `report()` takes the results of `assess()`, `compare_models()` and `model_guide()`: one HTML file with the summary, every figure that the result has, the tables, the methods in words, the
  settings, the call and the references.
* `methods_used()` of `compare_models()` records a model as its call (`sx_model('csc', baseline='weibull')`), not only its name.
* `model_call` of `assess()`, `compare_models()` and `model_guide()` holds every argument that differs from its default; it left out most of them.

## Readable output of model_scan() and model_guide() (2026-12-25)

* `model_scan()` prints a ranking that explains itself: the rows are in the order of the score (a model with a worse score could stand above a better one), `near best` marks the models within one standard error, IPA is in
  percent as in `assess()`, models near the best that predict no better than no covariates are named, the columns are explained, the reason is given for every model that could not be fitted, and `goal="effect"` prints the
  effects. With a horizon or a time after the last observed time the reading says NOT RELIABLE and names no best model. The numbers of `to_frame()` are the same.
* `model_guide()` starts with the answer in short. Where proportional hazards are not supported for a covariate, the calls to run take it into account (`tt()`, `strata()`, `anc=`); before, the call was the model whose
  assumption had just been rejected. Corrected: interval-censored times with a left limit of 0 stopped with a message about `times`; `parsurv()` is the recommended regression model for interval-censored times; `cure()` was
  both an alternative and "not for this question" with a plateau; `cox()`, `csc()`, `fg()` and `rforest()` were recommended for a formula without covariates, which they refuse; the survival of the families was missing there.
* `assess()` with the data of a model takes about half the time for large data (choice of the columns for the test of the censoring).

## A binary outcome in assess() (2026-12-25)

* `assess(p, outcome=y)`: predicted probabilities of a binary outcome are evaluated without times and without censoring, as in R: Brier score and IPA, AUC with the variance and tests of DeLong, calibration (logistic
  models: smooth curve, ICI, slope and calibration in the large), decision curve, ROC curve and the values at cutoffs, with weights, clusters, bootstrap band and validation by refitting. Sources: vectors, classifiers with
  `predict_proba()`, logistic and binomial models of statsmodels, and any class with `predict=`.
* **Numerical change** (shared core) decision curves and the values at cutoffs: a predicted risk that equals a threshold up to rounding is at the threshold (`decision_curve()`, `assess()`, `compare_models()`,
  `roc_curve(cutoff=)`); risks rounded to two decimals were left out at 0.35, 0.41 and 0.47, which the default grid holds with a rounding error; predictions with all their digits do not change.
* `assess()`: the test whether censoring depends on the columns of `data` was left out without a word when two columns were collinear; it now uses the linearly independent ones.

## Evaluators on every model and on models of other packages (2026-12-25)

* `assess()` takes any object with a method `predict(newdata, times, cause)` that gives the risk, as `compare_models()` did, and `AalenAdditiveFitter` of lifelines, whose curves have their own times.
* `assess()` and `compare_models()` name three mistakes that gave wrong numbers without a word: survival probabilities given as risks, a status coded 1 = censored and 2 = event, and a model of one type of event on an
  outcome with competing events.
* `pseudo_glm(type="survival")`: with competing events it is refused where the risk of a cause is evaluated (its complement is the risk of any event); with one type of event `cindex()`, `decision_curve()` and
  `compare_models()` accept it as `assess()` does.
* `assess()` with `time` and `status` leaves out subjects with missing covariates; numbers written as text are refused; a transposed matrix and a model function with one argument are named.

## Review of the computational core (2026-12-25)

* **numerical change** shared with R, as in `r/NEWS.md` 1.0.1: standard errors of `fg(censoring=)` with one dominating subject or a stratum without events; rows of weight 0 in `cox()`, `ph_test()`, `assess()` and
  `roc_curve()`; standard errors of the predictions of `parsurv()`, `cure()` and parametric `csc()` for covariates far from 0; weights at risk at the last times; small tail probabilities of the study design functions
  and the exact bound of `adaptive_inference()` with Fisher's test; cuts of forests between neighbouring numbers.
* **numerical change** shared with R, second pass of the review: `cox()` with a dominating late entrant; the median of `km()` and `turnbull()` when the curve reaches exactly 0.5; `logrank_test()` and `gray_test()` with a
  group without information; frailty with weights that are not whole numbers; the area of `roc_reg()` with the logistic link; case weights with a small sum in `parsurv()`, `adjusted_risk()` and `assess()`.
* Faster: gamma frailty with many events per cluster (6.1 s to 0.13 s for 16000 subjects in 50 clusters), robust standard errors of large data.
* `adjusted_risk(method="ipw")` with delayed entry stopped with an error of ctypes.
* Faster: predictions of parametric `csc()` models with proportional hazards for many subjects, `roc_curve(estimator="local")`.
* `fg(censoring=)` names the censoring (or entry) model when it cannot be estimated.
* The print of a diverging estimate begins with a note; errors in parallel computations are reported as exceptions.

## Target populations of `adjusted_risk()` (2026-12-24)

* New, as in R: `adjusted_risk(estimand=)` with "ATE", "ATT" (`focal`), "ATC", "overlap" and "matching" for the three estimators; the method `weights()` and `to_frame("weights")`; the figures `plot(which="propensity")` and
  `plot(which="balance")`.
* **numerical change** shared with R: `method="ipw"` with `B=0` has intervals from the influence function, and the standard errors of `method="aiptw"` with `B=0` take the clusters of the outcome model into account, as
  in `r/NEWS.md` 1.0.1.

## Port, stage P8 (2026-12-24)

* New: `sim_surv()` as in R: survival and competing-risks data with a known truth, with the covariates `sim_normal()`, `sim_binary()`, `sim_uniform()`, `sim_categorical()` and `sim_fixed()`, the censoring
  mechanisms `cens_exponential()`, `cens_weibull()`, `cens_uniform()`, `cens_administrative()`, `cens_dependent()` and `cens_informative()`, trial layouts by `sim_trial()` and `sim_look()`, and `sim_describe()`,
  which writes the algorithm of a result. The data for a whole-number `rng` are those of R with `rng = "core"`, and every function takes the result as `data`.
* New: `sim_study()` and `expand_scenarios()` as in R: performance of methods over simulated data sets with Monte Carlo errors and four figures; the replicates are kept in a JSON file and can run in several processes.
* New: the method `simulate()` of `cox()`, `parsurv()`, `cure()`, `csc()` and `directcif()` models.
* **numerical change** shared with R: quantiles of the normal distribution by algorithm AS 241 (last digits), times of piecewise exponential baselines solved exactly (about 1e-14), and the first of equally good
  cut points in forests, as in `r/NEWS.md` 1.0.1.
* With this stage every function of the R package has its counterpart.

## Port, stage P7 (2026-12-24)

* New: `sample_size_surv()` and `power_surv()` as in R: numbers of events and subjects and the power for the log-rank test, the Cox model, competing risks and restricted means, by formulas, the model of Lakatos
  and simulation, with the figure of the power.
* New: `gs_design()`, `cond_power()`, `curtail_bounds()`, `gs_monitor()`, `gs_rci()`, `gs_derived()` and `monitor_plot()` as in R: group-sequential designs, their monitoring and intervals, with their figures.
* New: `adaptive_design()`, `cond_error()`, `adaptive_crp()`, `adaptive_analysis()`, `cp_futility()`, `adaptive_inference()`, `adaptive_logrank()` and `adaptive_plot()` as in R: adaptive designs with
  combination tests, the re-assessment of the second stage and the final inference.
* **numerical change** shared with R: arguments that are not given to `power_surv(design=)` and `sample_size_surv(design=)` are those of the design, and the limits of the stage-wise inference are found by
  a faster search (differences below 3e-10), as in `r/NEWS.md` 1.0.1.

## Port, stage P6 (2026-12-24)

* New: `rforest()` as in R: random forests for survival, competing risks, regression, classes, ordered classes, several responses, pseudo-values and without a response, with `importance()`, `min_depth()`,
  `partial_dependence()`, `proximity()` and fourteen figures. The forests are those of R with `rng = "core"` and the same seed.
* New: `forest_tree()` and `representative_tree()` as in R: one tree as a table and a figure, and the tree closest to all others by five distances.
* New: `causal_forest()` and `average_effect()` as in R: effects of a treatment that differ between subjects, for numbers, 0/1 responses and censored times, with five figures.
* **numerical change** shared with R: the refits of `importance()` keep the weights of the causes, and a row without an out-of-bag effect in a causal forest has a missing standard error, as in
  `r/NEWS.md` 1.0.1.
* `sx_model()`, `compare_models()`, `model_scan()`, `assess()`, `cindex()`, `roc_curve()`, `adjusted_risk()`, `cif_coherent()`, `predictive_bound()` and `model_guide()` take forests, as in R.
* **numerical change** shared with R: the size of the bootstrap sample of `rforest()`, the threshold of `min_depth()`, the cut points of `splitmethod="extratrees"`, the independence of the unit of the data, as in `r/NEWS.md` 1.0.1.
* `survx.sklearn.ForestSurvival`: random survival and competing-risks forests as a scikit-learn estimator, with `feature_importances_`.

## Port, stage P5 (2026-12-24)

* New: `model_guide()` as in R: for a stated aim and estimand, the route with its reasons, every model of the package with the call to run, the comparison of parametric families, the tests of
  proportional hazards and five figures. `rforest()` and `causal_forest()` are listed as not available until they are ported.
* **numerical change** shared with R: the changes of `model_guide()` listed in `r/NEWS.md` 1.0.1.
* New: `term_value()` as in R: the value of every term of a fitted model (likelihood-ratio test, AIC and BIC, cross-validated prediction, change of the coefficients, bootstrap), for one model or
  several, with a figure.
* **numerical change** shared with R: `update()` of a model fitted with a dot in its formula keeps the covariates of the dot, and the changes of `term_value()` listed in `r/NEWS.md` 1.0.1.
* New: `separable_effects()` as in R: separable direct and indirect effects of a treatment with competing events by the parametric g-formula and two weighted estimators, for baseline and time-varying
  covariates, with a sensitivity function, bootstrap intervals, a figure and `report()`.
* **numerical change** shared with R: `separable_effects()` refuses `offset()` in every formula and an arm without an event of interest for `method="ipw_y"`, and takes times equal to an end point up to
  rounding as that end point, as in `r/NEWS.md` 1.0.1.
* New: `adjusted_risk()` as in R: absolute risks and cumulative incidences under each value of a treatment, their differences and ratios, by standardisation, inverse probability weighting and the
  augmented estimator, for every model of the package, with bootstrap intervals, weights and balance, a figure and `report()`.
* **numerical change** shared with R: the treatment model does not depend on the units of the covariates any more, and `cindex()` of an `fg()` model with `frailty()` keeps the competing events, as in
  `r/NEWS.md` 1.0.1.
* Corrected: data frames of polars were refused by every function (they have no `keys()`). They now give the result of the same pandas data frame, and the categories of a polars `Enum` are the levels of
  the variable in their order.
* New: `time_effects()` as in R: which effects of a Cox, cause-specific Cox or Fine-Gray model change with time, in which form, and the model with these forms, with predictions, figures, a bootstrap of the
  whole procedure and `report()`.
* **numerical change** shared with R: `ph_test()` with delayed entry and `transform="km"` warns when the Kaplan-Meier estimate falls to 0 early, and gives a missing value in place of rounding errors, as in
  `r/NEWS.md` 1.0.1.

## Port, stage P4 (2026-12-24)

* New module `survx.sklearn` for scikit-learn (1.6 or later, optional: `pip install "survx[sklearn]"`): `CoxSurvival`, `ParametricSurvival`, `FineGraySurvival`, `PenalizedFineGray`,
  `CauseSpecificSurvival` and `DirectCIFSurvival` for pipelines, cross-validation and grid search, with the parameters and defaults of the functions; `make_outcome()`, `cumulative_incidence()`
  and scorers for concordance, Brier score, integrated Brier score and AUC. It computes nothing of its own and has no counterpart in R.
* New: `predictive_bound()` as in R: lower predictive bounds of the time of an event of a cause, calibrated on data that were not used for the fit, with its figure.
* **numerical change** shared with R: `predictive_bound()` with a formula with a dot, and at a level where the estimating function is 0 up to rounding, as in `r/NEWS.md` 1.0.1.
* Formulas know `as.integer()`.
* Corrected: `assess()`, `cindex(newdata=)` and other functions that evaluate a model on data stopped for a column whose name needs backticks, such as `body mass`; a covariate named `x-y` was
  taken for `x` and `y` when the rows with missing values were looked for.
* New: `roc_curve()` as in R: ROC curves, AUC and thresholds of markers, risks and models for survival, competing risks and binary outcomes (cumulative, incident and static definitions, seven
  estimators, partial areas, smoothed curves, bands, bootstrap, validation by refitting, two figures); `roc_compare()`, `roc_multiclass()`, `roc_reg()` (ROC curves with covariates) and `roc_power()`.
* **numerical change** of the shared core: `roc_power(index="sensitivity")`, ties of a cut-off criterion that differ by rounding, and `roc_curve(landmark=)` with competing events, as in `r/NEWS.md`
  1.0.1. Covariates with large values are no longer refused by `roc_reg()`.
* New: `compare_models()` and `sx_model()` as in R: cross-validated comparison of any models of the package, or of models of the user and of other packages given as functions, with paired
  tests, likelihood-ratio tests of nested models, clusters, delayed entry with a landmark, and a figure. `model_scan()`: every suitable model fitted and ranked in one call, with four figures
  and an HTML report by `report()`. The random forest of R is not available in Python yet and is refused by name.
* **numerical change** of the shared core: the paired difference of two models with the same predictions is 0 and has no p-value, as in `r/NEWS.md` 1.0.1.
* New: `assess()` as in R: one call evaluates models or risks by the Brier score, AUC, calibration, ROC curve, net benefit, concordance, D and values at cutoffs, with comparisons, weights, clusters,
  censoring models, landmark times and validation by refitting, and six figures. Models of lifelines and scikit-survival are asked for their risks directly.
* New: `landmark()` as in R: landmark Aalen-Johansen estimates and the three landmark supermodels, with covariates measured over time.
* **numerical change** of the shared core: `fg()`, `fg_path()` and `ph_test()` with delayed entry without expanded data, much faster and exact also with very large risks, as in `r/NEWS.md` 1.0.1.
* **numerical change** of the shared core: R2_D of `measures="d"` was too large (a factor pi/8 was missing), as in `r/NEWS.md` 1.0.1.
* **numerical change** of the shared core: the ends of a weighted ROC curve are exact, as in `r/NEWS.md` 1.0.1.
* New: `cindex()` and `decision_curve()` as in R: the concordance index of Harrell and Uno, also with competing risks, with standard error, weights and clusters; net benefit of one or
  several models or risks, with its figure. Both take a score or risks as numbers, or any fitted model that predicts risks.
* New: `risk_input()`, predicted risks of any other package with their table and histograms, and `assess_register()`, `assess_registered()`, `assess_unregister()`, the register of prediction
  functions of `assess()`, which follows.
* `brier_score()`, `auc_t()` and `calibration()` refuse a `cause` that is no whole number, as in R.
* Shared core: the net benefit is computed 5 to 8 times faster and the concordance index about a third faster, with the same values; without a comparable pair the influences of `cindex()` are missing.

## Port, stage P3 (2026-12-23)

* New: `ph_test()`, `link_test()` and `cum_resid_test()` as in R, with their figures: tests of proportional hazards (Cox, cause-specific, Fine-Gray), of the link of `directcif()`, and of
  its effects, functional form and link by cumulative residuals.
* **numerical change** of the shared core: `cum_resid_test(type="time")` uses the efficient score and no longer depends on the origin of a covariate; the simulation is 2 to 11 times faster
  with other draws for small grids; `ph_test()`, `link_test()` and `cum_resid_test()` with covariates far from 0, as in `r/NEWS.md` 1.0.1.
* New: `pseudo_glm()`, `cif_coherent()` and `fg_path()` as in R, with their classes, methods and figures: regression on pseudo-observations; cumulative incidences of models fitted one cause
  at a time made coherent, with intervals; penalised Fine-Gray regression (LASSO, ridge, elastic net, SCAD, MCP) with cross-validation and BIC.
* **numerical change** of the shared core: `pseudo_glm()` with covariates far from 0 or on extreme scales, and pseudo-observations in linear time, as in `r/NEWS.md` 1.0.1.
* `pseudo_glm()` of the shared core takes Newton steps near the solution, so that few events or an extreme covariate value no longer stop the fit at `max_iter`.
* **numerical change** of the shared core: `fg_path()` is 7 to 10 times faster without delayed entry and censoring model, and SCAD and MCP converge in more cases, as in `r/NEWS.md` 1.0.1.
* Formulas with hundreds of terms are read in linear time (200 terms: 13 ms instead of 63 ms); a formula with more terms than can be written out is refused with a message that
  names `response ~ .` (before: `RecursionError`).
* `pseudo_glm()` and `cifreg_binom()` without covariates print where the estimates are found.
* New: `cifreg_binom()` as in R: direct binomial regression of the cumulative incidence at one time, with both links, censoring models, groups, weights, offsets and clusters, every
  method, and the forest plot of the effects.
* **numerical change** of the shared core: `cifreg_binom()` with covariates far from 0 or nearly collinear, and about 40% less time for large data, as in `r/NEWS.md` 1.0.1.
* New: `cif_plot()` as in R: the curves of `cif_data()` as a figure, one model or several, in panels, in one panel or stacked, with the Aalen-Johansen estimate, the numbers at risk and the
  band of `aj()`. Without `rng` a figure with a Fine-Gray or cause-specific Cox model has no intervals.
* Figures: the values written at `mark_times` are computed at these times (they were read from the grid of the drawn curve, an error of up to about 0.005 for parametric models).
* Figures: a stacked figure tells from what time the incidences add up to more than 1, and names the rest "No event of these causes" when only some are drawn; names of causes must
  differ; long titles and notes stay on the page at every resolution.
* New: `cif_data()` as in R, for `fg()`, `csc()`, `directcif()` and `aj()`, one model or several: curves at covariate values, averaged and unadjusted, with bootstrap or analytic limits.
* **numerical change** of the shared core: predictions, curves and residuals of `cox()`, `csc()` and `fg()` do not depend on the origin of a covariate, covariates of the censoring
  models may lie far from 0, and a row far outside the data has the limit of its incidence, as in `r/NEWS.md` 1.0.1. The curves of `csc()` for many rows are about 6 times faster.
* The figures refuse `newdata` with a missing covariate, as `cif_data()` does; `predict()` returns a missing value for such a row.
* New: `hazard_np()` as in R, with `summary()`, `to_frame()` and `plot()`; the choice of the bandwidth is linear in the number of events (shared core, see `r/NEWS.md` 1.0.1).
* New: `directcif()` as in R: the joint, weighted and constrained estimators with all baselines, links, options and methods, and the figure of the cumulative incidences.
* A missing covariate in `newdata` gives a missing prediction of `directcif()`; `newdata` without rows is refused by every model.
* **numerical change** of the shared core: `directcif()` with covariates far from 0 or nearly collinear, and the unit of time of its constrained estimator, as in `r/NEWS.md` 1.0.1;
  the fits are 1.5 to 3.5 times faster with the same results.
* `update()` of a copied or stored `fg()` fit keeps the default rule for the variance.
* New: `cure()` as in R: mixture and non-mixture cure models with all latency distributions, delayed entry, case weights, clusters, every method and the figure.
* **numerical change** of the shared core: hazards at time 0 and at infinity are limits (`cure()`, generalised gamma of `parsurv()`); `cure()` with covariates far from 0 or
  nearly collinear and with a Gompertz latency in any unit of time, as in `r/NEWS.md` 1.0.1. The fits of `cure()` are 2 to 7 times faster with the same maxima.
* Generalised gamma fits of `parsurv()`, `csc()` and `cure()` are 3 to 10 times faster from about 500 subjects on, with the same estimates; as in `r/NEWS.md` 1.0.1.
* `weights` longer than the data are refused by `parsurv()`, `cure()` and `directcif()`.
* New: `dist_plot()` as in R: four panels for choosing a distribution (formula), and the Cox-Snell residual plot of `cox()`, `parsurv()` and `csc()`.
* Residuals of `cox()` and `csc()` are about twice as fast for large data, with the same results.
* New: `hazard_plot()` as in R for the fits of `parsurv()` and of `csc()` with a parametric baseline, one or several.

## Stability of the fits (2026-12-23)

* **numerical change:** `Event(timefix=True)` compares two times with each other and not with the mean time, as in `r/NEWS.md` 1.0.1: the result does not depend on the unit of time.
* Every argument of every function and method refuses values without a meaning with an error of the package that names the argument
  (`python/tests/test_arguments.py`). New: the range of `level` and `cause` in the methods of a fit, `labels`, `cause_names`, `conf_int`, `init`, `newdata` (type, infinite values).
* **numerical change:** the corrections of the shared core listed in `r/NEWS.md` 1.0.1: nearly collinear covariates, covariates far from 0, the unit of time of the Gompertz
  model, wide intervals of interval-censored times, and the report of a diverging shape parameter. Numbers of 1e7 or more are printed in scientific notation.
* `validation/python_oracles/stability.py` compares SurvX with the published Python packages on hard data.

## Port, stage P0 (2026-12-23)

* **numerical change:** the default standard error of `brier_score(se = True)` and `auc_t(se = True)` is that of R 1.0.1, `se_type = "estimated"` (the
  estimated censoring distribution is accounted for); the former values are those of `se_type = "conservative"`.
* `brier_score()` and `auc_t()` gain `weights`, `cluster` and `se_type`; `calibration()` gains `weights`, `cluster`, `band` with `rng`, `smoother` and `bandwidth`.
* New: `methods_used()`, `estimates()` (for the regression models to come), `sx_references()` as in R, with its printed form (`short` is removed), and `show_versions()`.
* Every public function checks its arguments as R does and names the argument in the message; choices may be abbreviated.
* The results of tests print as a short report (R class `SurvXTest`); a generic without a meaning for an object stops with what to use instead.
* The formula layer follows R 1.0.1: `frailty()` with `strata()`, and the messages for new data with missing variables, new levels or other types.
* A shared layer for figures (matplotlib, optional); the figures come with the models.
* The interface is compared with R by `tests/test_contract.py`; results, prints and messages by golden files of R 1.0.1.

## Port, stage P1 (started 2026-12-23)

* New: `km()` and `aj()` as in R, with `summary()`, `predict()`, `to_frame()` and `plot()`; `area_test()`, `pepe_mori_test()` and
  `fixed_time_test()`; `rmtl()` and `rmtl_test()`; `turnbull()` for interval-censored times. Random numbers need `rng`;
  a number up to 2**31 - 1 gives the draws of R with `rng = "core"`.
* The figures draw every curve up to the last observed time of its group, mark the censored times and give the numbers at risk below the panels;
  the intervals of the figure of `aj()` have the level of the fit.
* The figure of `rmtl()` sets the groups side by side at every horizon, so that their intervals can be told apart. `vcov()` returns a `NamedMatrix`.
* Warnings point at the line of the user.
* `style={"font.size": ...}` of a figure scales all its texts.

## Port, stage P2 (started 2026-12-23)

* New: `cox()` as in R, with strata, delayed entry, case weights, clusters (robust variance), `offset()`, time-varying coefficients `tt()` and a shared gamma
  `frailty()`, and `tt_effect()`. The fits have `summary()`, `coef()`, `vcov()`, `confint()`, `logLik()`, `AIC()`, `BIC()`, `predict()`, `residuals()`, `anova()`,
  `update()`, `model_matrix()`, `to_frame()` and `plot()`. The variance matrix as an attribute is `vcov_matrix`, since `vcov()` is the method.
* New: `fg()` as in R, with strata, delayed entry (`entry_weights`), case weights, clusters, `offset()`, censoring groups, Cox models for the censoring and entry times,
  the four kinds of variance (the bootstrap needs `rng`) and a shared gamma `frailty()`, in every combination. `predict(se=True)` gives analytic standard errors of the incidence, and
  `plot()` draws the predicted incidence with pointwise intervals.
* `simulate()` of a fitted `cox()` model waits for the simulator and stops with a message until then.
* Formulas: `offset()` is evaluated by the functions that support it and refused by the others.
* The functions of time in `tt` receive all times as one array: use `numpy.log`, not `math.log`.

## Port, stage P3 (started 2026-12-23)

* New: `parsurv()` as in R: eight distributions on the PH and AFT scales, delayed entry, interval-censored times, strata, case weights, clusters (robust variance), `offset()`,
  covariates of the shape parameters (`anc`, a dict of formulas) and a shared gamma `frailty()`. `plot()` draws the fitted survival curves with the non-parametric curve; `simulate()` waits for the simulator.
* New: `csc()` as in R, with Cox baselines (`CSCFit`) and parametric baselines (`ParCSCFit`): strata, delayed entry, clusters, `offset()` and `cause_offset` (a dict of cause number and formula),
  cumulative incidences with intervals, residuals, `anova()`, and figures of the profile, marginal and unadjusted curves; the bootstrap of the Cox baselines needs `rng`. `simulate()` waits for the simulator.
* `anova()` checks that the distributions, scales, knots and shape covariates of parametric models are nested.
* Printed tables are wrapped before a line reaches 80 characters, as in R.

## R side, to follow in the port (2026-12-22)

* numerical change: `predictive_bound(split = )` meets a share that is not one over a whole number by 20 folds (nearest 5%); `term_value()` computes its Wald p-values from the lower tail.

## Core (2026-12-23)

* numerical change: the generalized gamma likelihood is differentiated analytically; standard errors of difficult fits change and no longer depend on the floating-point setting of the process.
* numerical change: generalized gamma models with |Q| above about 10: the survival function far in the lower tail is no longer rounded to 1.
* numerical change: spline models with delayed entry: parameters for which the cumulative hazard falls between entry and exit are refused during the fit.
* **numerical change:** `parsurv()` and `csc()` with log-normal or generalized gamma baselines and interval- or left-censored times: early intervals no longer lose their
  digits (see `r/NEWS.md`).
* Faster `km()`, `aj()`, `logrank_test()`, `gray_test()` and `rmst()` for large data; identical results.
* `calibration()` takes about half the time (unused measures are no longer computed, the smooth curve is fitted once); identical results.
* The functions of the port are compared with lifelines, scikit-survival, statsmodels, comprisk and pycmprsk in `validation/python_oracles/`.
* `cox()`, `fg()` and `csc()` refuse a covariate that does not vary within the strata, with an error that names it.
* An incidence that is 1 up to rounding has no interval.
* numerical change: `fg(censoring_strata=)` with groups that are not the model strata: after the last observation of a group its subjects with a competing event leave the risk set.
* numerical change: the same rule with a Cox model of the censoring time, and in the weighted direct model.
* The standard errors of `fg().predict(se=True)` are computed only at the requested times (0.06 s instead of 18 s for 20000 subjects and 100 profiles), with the same values.
* numerical change: weighted Fine-Gray and weighted direct models with delayed entry, case weights that are not whole numbers and such groups: the end of a group is decided on exact sums.
* numerical change: Fine-Gray model with `frailty()` and an offset, weights, strata, censoring groups or a censoring model: the test of the frailty has its log-likelihood without frailty (it was missing).
* A stratum without events of the cause gives an incidence of zero with standard error zero in the coherent incidences.
* numerical change: `calibration(smoother = "pseudo")`: the automatic bandwidth always counts the largest predicted risk, so that R and Python agree with tied predictions;
  a given bandwidth that is a whole share of the subjects holds that share exactly. Simulated trials with allocations such as 0.6 have the stated number of subjects
  in the experimental group. New header `rounding.hpp`: whole numbers from products such as level * B do not depend on the last bit.
* Parametric AFT fits with exact times keep the logarithms of the times during a fit and are faster; results unchanged, bit for bit.

## Core (2026-12-21)

* numerical change: `sc_cure_fit2` without starting values and with cure covariates keeps the best converged fit of three starts (cure coefficients 0, -1, +1; intercept at most -6 for the last two).
* `sc_logrank` and `sc_gray_test` refuse a negative time (return code -2), as the other functions of the core; the text of code -2 names covariates, offsets and weights.
* numerical change (stopping rule only): the Turnbull estimator compares the change of the log-likelihood on the relative scale; same estimate, no run to `max_iter` with about 10^5 subjects.

## Development version (unreleased)

- Shared core, **numerical change (correction)**: new `sc_seed_stream` (seeds of further random streams are no longer
  `seed + k`), which the port must use; the inversion of cumulative hazards of the simulator now converges when the hazard
  rises steeply.
- R side, still to port: `term_value()` (R9 S4; `r/R/zzk-term-value.R`): the refit loop over the terms of a formula, the blocks of fit,
  prediction (through `compare_models`), inference and complexity, the group of design features; no new core function.
- Core, numerical change: the predictive values of `sc_roc_cd` with the weighting estimator are the weighted true positives over the weighted positives and the weighted true negatives over the weighted negatives (before: a weighted count over an unweighted count, outside [0, 1] under censoring); `sc_roc_at` takes predictive values by Bayes' rule from sensitivity, specificity and the prevalence of the curve.

- **Python debt (2026-12-12, R8c stage 1):** `roc_curve()` (`r/R/zzf-roc.R`, all case definitions; core `sc_roc_static`, `sc_roc_id`, `sc_roc_cd`, `sc_roc_contrast`, `sc_roc_binary`, `sc_roc_cutoff`; bindings generated), class `SurvXROC` (print, plots, tables, confint).
- Core: new `sc_fg_path` (penalised Fine-Gray paths, `fg_path()` of the R package; bindings generated); no change of existing results. The port waits for plan step R9.
- Core: new `sc_pseudo_calibration` (pseudo-value smoother of `calibration()`), `sc_trial_*`, `sc_sim_switch*`, `sc_sim_curves`, `sc_sim_pwx*`, `sc_sim_performance`, `sc_sim_seeds` (bindings generated); no change of existing results. The port must still follow: `calibration(smoother = "pseudo")`, `sim_trial()`, `simulate()` of fitted models, hazards `h(t, x)`, `sim_study()` and `expand_scenarios()`.
- Core, numerical change: the quadrature of the cumulative incidence of parametric cause-specific hazards (`par_cif`, used by `sc_parcsc_predict2`, `sc_sim_cs_truth` and `sc_sim_sep_cs`) checks every panel against the identity sum_k {F_k(b) - F_k(a)} = S(a) - S(b) and refines it until it holds to 1e-11. Predicted incidences, standard errors and limits of parametric cause-specific models change where the previous panels were inaccurate.
- Core, numerical change: the restricted mean of parametric models (`par_rmst`, used by `sc_par_predict2` and `sc_power_rmst`) refines its panels and grades towards zero; results change where the fixed panels were inaccurate. `par_cif` also grades towards zero independently of the order of the singularity and breaks at spline knots. `sc_sim_switch_truth` returns the restricted mean (signature changed).
- Core: new `sc_sim_marker` and `sc_sim_marker_truth` (markers with known truth for `sim_surv(marker = )` of the R package; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- Core: the time-varying terms of `sc_sim_tt` and `sc_sim_sd_tt` (and their truth) gain a tabulated function of time (types 3 and 4); no change of existing results.
- Core: new `sc_sim_additive_check`; the scale code of the specifications of the `sc_sim_*` generators gains proportional odds and additive hazards (`ParSpec::link`, zero for every fitted model); no change of existing results.
- Core: new `sc_sim_cluster_uniform` and argument `u1` of `sc_sim_sd`, `sc_sim_sd_tt`, `sc_sim_dcif`, `sc_sim_dcif_tvc` (clustered data of `sim_surv()` in the R package; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- Core: new `sc_sim_binary_logit`, `sc_sim_normal_linear`, `sc_sim_discrete`, `sc_sim_discrete_truth`, `sc_sim_sep_cs` (simulator: treatment assignment, competing events in discrete time, truth of the separable effects; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- R: new `sim_describe()` and `report()` for simulated data, and the correction of a censoring specification list that `sim_surv()` ignored with `cure` or within censoring groups; to be ported with `sim_surv()` (plan step R9). No core change.
- Core: new `sc_sim_tt` and `sc_sim_tt_truth` (data and truth with time-varying effects on the cause-specific hazards for `sim_surv()` of the R package; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- No core change at the end of stage SIM2. R: `sim_surv(entry = )` draws one sequence of subjects that does not depend on `n`; the port of `sim_surv()` (plan step R9) must follow this block scheme.
- Shared core: the `sc_sim_*_truth` functions accept `tau = 0` (restricted mean not computed). R: `summary()` of simulated data adds the cumulative incidence of the whole population (to be ported with `sim_surv()`). No numerical change.
- Core: new `sc_sim_calib` (calibration of simulated data to a censoring proportion and to shares of the causes for `sim_surv(target = )`; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- Core: new `sc_sim_cure` and `sc_sim_cure_truth` (data and truth of mixture and promotion-time cure models for `sim_surv(cure = )`; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- Core: new `sc_sim_frailty` (log frailties of mean one, gamma or log-normal, with a Gaussian copula between columns, for `sim_surv(cluster = , frailty = )`; bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
- Core: no change (`sim_surv(censoring_strata = )` of the R package, censoring groups, is R-side layout over the same `sc_sim_censor`; the port waits for plan step R9). Earlier: (`sim_surv(entry = )` of the R package uses `sc_sim_censor`); the port of `sim_surv()` waits for plan step R9.

* The core computes parametric cause-specific predictions with longer quadrature panels (same accuracy).
* **Numerical change (core):** cumulative incidences of cause-specific models are limited to 1 over the causes.
* Core, numerical change: the quadratures of the restricted mean time lost of the direct models and of the true restricted means of the generators are refined where the function is steep.
* Core: new function `sc_sim_interval` (interval censoring of simulated data). The simulator is not yet part of the Python package. No numerical change.
* Core: `sc_sim_sd_tt`, `sc_sim_sd_tt_truth`, `sc_sim_dcif_tvc`, `sc_sim_dcif_tvc_truth` (simulator, time-varying effects on the subdistribution and cumulative incidence scales). The Python function follows with the port of the simulator.
* Core: new `sc_sim_cov` (covariates with given marginals and a Gaussian copula for `sim_surv()`, bindings generated); no change of existing results. The port waits for plan step R9.

* Core: new `sc_sim_cs`, `sc_sim_cs_truth` (generation of survival and competing-risks data with the truth, bindings generated); no change of existing results. The port of `sim_surv()` waits for plan step R9.
* Core: new `sc_sim_sd`, `sc_sim_sd_truth` (generation of data with a proportional subdistribution hazard and its truth, bindings generated); no change of existing results.
* Core: new `sc_sim_dcif`, `sc_sim_dcif_truth` (generation of data from the joint and constrained models of the cumulative incidence and its truth, bindings generated); no change of existing results.
* Core: new `sc_ad_surv` (stage-wise statistics of an adaptive survival trial from cumulative log-rank statistics, bindings generated); no change of existing results. The Python port of `adaptive_logrank()` waits for plan step R9.
* Core: new `sc_ad_pvalue`, `sc_ad_bound`, `sc_ad_estimates` (overall and repeated p-values, exact and repeated confidence bounds and point estimates after a two-stage adaptive design, bindings generated); no change of existing results. The Python port of `adaptive_inference()` waits for plan step R9.
* Core: new `sc_ad_levels`, `sc_ad_cef`, `sc_ad_crp_gs` (adaptive two-stage designs, bindings generated); no change of existing results. The Python port of `adaptive_design()`, `cond_error()`, `adaptive_crp()` follows R in plan step R9.
* Core: new `sc_ad_condpower`, `sc_ad_reassess`, `sc_ad_cef_inv` (conditional power and re-assessment of the second stage of adaptive designs, bindings generated); no change of existing results. The port of `adaptive_analysis()` and `cp_futility()` follows R in plan step R9.

* Core: new `sc_gs_stagewise` (stage-wise p-value, confidence interval and median unbiased estimate after a group-sequential test); numerical change in a limit case only: the integration grid returned `NaN` for a continuation region lying entirely in the far tail (see `r/NEWS.md`). The Python port of `gs_monitor()` follows R (`docs/PORT_INVENTORY.md`).
* Core: new `sc_gs_rci` (critical value of the parent test and repeated p-value, J&T 2025 ch. 10). The Python port of `gs_rci()` follows R (`docs/PORT_INVENTORY.md`).

- (2026-12-06) R `gs_design(equivalence = )` (two-sided equivalence of the hazard ratio) needs no new core function: it is the inner-wedge design of the shared core with the roles of the hypotheses exchanged; the Python port must follow the R layer (argument `equivalence`, the printed words and figures). No numerical change.
- (2026-12-06) New core function `sc_gs_imax_fixed` (maximum information and boundaries of a fixed boundary family for the group-sequential designs), bound in `_bindings.py`; the Python port of `gs_design()` waits for R9.
- (2026-12-06) New core functions `sc_gs_info_events`, `sc_gs_survival`, `sc_gs_expected` and `sc_gs_scales` (survival layer of the group-sequential designs), bound in `_bindings.py`; R uses them in `gs_design()`. The port follows in R9 (`gs_design()`, class `SurvXGSDesign`, `design =` of `sample_size_surv()` and `power_surv()`).
- (2026-12-06) New core functions `sc_directcif_cumres_time_w` and `sc_directcif_cumres_resid_w` (the same processes for `directcif(estimation = "weighted")`, with the effect of the estimated weights in the null distribution), bound in `_bindings.py`; R uses them in `cum_resid_test()`. The port follows R in plan step R9.
- (2026-12-06) New core function `sc_directcif_cumres_resid` (cumulative residuals of the joint `directcif` likelihood over a covariate, over the linear predictor and the omnibus process over time and covariate, with multiplier resampling; the integral of the cause-specific hazard is `DirectCIFModel::cause_hazard_integral`; `survcore/cum_resid.hpp`), bound in `_bindings.py`; R uses it in `cum_resid_test(type = "covariate" / "link" / "omnibus")`. No numerical change of existing functions. The port follows R in plan step R9.
- (2026-12-06) New core function `sc_directcif_cumres_time` (score process over time of the joint `directcif` likelihood with multiplier resampling; `survcore/cum_resid.hpp`), bound in `_bindings.py`; R uses it in `cum_resid_test()`. The port follows R in plan step R9.
- (2026-12-06) New core function `sc_aj_diff_band` (band for the difference of two cumulative incidences and Kolmogorov-Smirnov type test; `survcore/aj_band.hpp`), bound in `_bindings.py`; R uses it in `aj(test = "ks")`. The port (R9) must provide `test = "ks"` with the attribute `diff_band` and the same messages, and `cif_plot(band = )`. No numerical change.
- (2026-12-06) New core function `sc_aj_band` (simultaneous confidence band for the cumulative incidence, multiplier resampling; `survcore/aj_band.hpp`), bound in `_bindings.py`; R uses it in `aj(band = )` and `km(band = )`. The Python port (plan step R9) must provide `band`, `band_range`, `B`, `seed` and `rng` of `aj` and `km` with the same output columns and messages. No numerical change.
- (2026-12-06) New core functions `sc_wald_subset` (Wald test of a subset of the parameters) and `sc_directcif_score_test`
  (score test, model-based or robust, for the joint likelihood of the direct models; `survcore/score_test.hpp`), bound in
  `_bindings.py`; R uses them in the new `link_test()`. The Python port (plan step R9) must provide `link_test` with the same
  arguments, table, notes and messages. No numerical change.
- (2026-12-06) New core functions `sc_directcif_rmtl2`, `sc_constrainedK_rmtl_cov` and `sc_constrained_rmtl` (model-based
  restricted mean time lost of the direct models with delta-method standard errors; `survcore/direct_rmtl.hpp`), bound in
  `_bindings.py`; R uses them for `predict(<DirectCIFFit>, type = "rmtl")`. The Python port of `directcif` and its `predict`
  (plan step R9) must take `type = "rmtl"` with the same messages. No numerical change.
- (2026-12-06) R `directcif(estimation = "constrained")` calls the core function `sc_constrainedK_fit2` (delayed entry, case
  weights, clusters, robust variance; ADR-029) through the new R wrapper `SX_constrainedK_fit2`, only when one of these options
  is given; the other constrained fits use the earlier entry points. The Python port of `directcif` (plan step R9) must take the
  same arguments and refusals. No numerical change.
- (2026-12-06) R `directcif(estimation = "weighted")` now calls `sc_directcif_fit2(estimation = 1)` with delayed entry, case
  weights, clusters, strata, offsets, `tvc`, `censoring_strata`, `entry_weights`, `censoring`, `truncation` (the wrapper
  `SX_direct_fit2` of R passes the arguments of the weighted estimator; in the core, `sc_directcif_fit2(estimation = 1)` no
  longer forms the sandwich of `subdist_fit` that it then recomputed over the clusters: same results, the plain weighted fit as fast
  as `sc_subdist_fit` plus `sc_subdist_var_ipcw`). The Python port of `directcif`
  (plan step R9) must take the same arguments and refusals. Numerical change (round-off only): the `"ipcw"` and `"robust"`
  variances of plain weighted fits differ from those of `sc_subdist_fit` / `sc_subdist_var_ipcw` by at most 4e-12 of their
  largest element; estimates and model variance identical.
- (2026-12-06) New core functions `sc_directcif_nparam2`, `sc_directcif_fit2` (joint estimator: delayed entry, case weights,
  offsets per cause, covariates of the baseline parameters for strata and time-varying effects, clusters with the robust variance;
  `estimation = 1`, the weighted estimator, returns -8 until it is built) and `sc_directcif_predict2`; bindings generated.
  `sc_directcif_fit`, `sc_directcif_fit_ic`, `sc_directcif_predict` and `sc_directcif_predict_mean` now call them and give
  identical results. R `directcif()` uses them through `Event(time, status, entry = )`, `weights`, `robust`, `cluster()`,
  `strata()`, `offset()`, `cause_offset`, `tvc`; the Python port of `directcif` (plan step R9) must take the same arguments. No
  numerical change.
- (2026-12-05) New core function `sc_power_rmst` (sample size or power of a comparison of restricted mean survival times,
  Royston & Parmar 2013, with the Monte Carlo variance inflation and the choice of the horizon); `sc_power_sim` gains test 5 (the
  difference of the restricted means) and the arguments `tau`, `rmst_est` (its signature changed; no Python caller yet); bindings
  generated. R `sample_size_surv()`/`power_surv()` use them through `type = "rmst"`, `method = "royston_parmar"`, `tau`,
  `rmst_estimator`, `phi_size`, `phi_reps`; the Python port (plan step R9) must take the same arguments. No existing result changes.
- (2026-12-05) New core function `sc_power_sim`: power, or sample size by search, of a two-group or one-covariate comparison by
  simulation of the trial (cause-specific hazards, entry, loss, noncompliance and drop-in, strata, subdistribution mixture, a normal
  covariate and an adjusting covariate) and of its analysis (log-rank, Cox score, Cox Wald, Gray, Fine-Gray Wald); binding generated.
  R `sample_size_surv()`/`power_surv()` use it through `method = "simulation"`, `test`, `nsim`, `seed`, `rng`; the Python port of
  these functions (plan step R9) must take the same arguments. No existing result changes.
- (2026-12-05) Core `sc_power_events` gains method 2, Hsieh & Lavori (2000) eq. (2) for a covariate that is not binary (the
  argument `p_alloc` carries its variance); the earlier methods are unchanged. R `sample_size_surv()`/`power_surv()` use it through
  `sd_x` and `r2`; the Python port of these functions (plan step R9) must take the same arguments.
- (2026-12-05) New core function `sc_power_size`: one row of a closed-form design (events or power, subjects, group sizes, rounded
  numbers, allocation share and variance inflation factor) in one call; R uses it, the Python port should too. Binding generated.

- (2026-12-05) New core function `sc_cure_fit2` (cure model with case weights and the robust variance over clusters; `sc_cure_fit` is now this call without them, bit-identical); binding regenerated. R `cure()` takes `weights`, `robust` and `cluster()`; the Python port of `cure()` (plan step R9) must follow R. The formula layer message that refuses `strata()` and `cluster()` now reads "... available in cox(), parsurv() and csc() (cluster() also in cure()), not in ...", as in R. No numerical change.

- (2026-12-05) R `parsurv()` takes weights, `robust`, `cluster()`, `strata()`, `offset()`, `anc` and `predict(type = "mean")` through the core functions `sc_par_fit2`, `sc_par_predict2` and `sc_par_residuals2` (already bound); the Python port of `parsurv()` (plan step R9) must follow R. The formula layer message that refuses `strata()` and `cluster()` now names `cox()`, `parsurv()` and `csc()` with a Cox baseline, as in R. No numerical change.

- **Numerical change (2026-12-03), R `time_effects()` of an `fg()` fit:** the screening test is the test of `ph_test()` for `fg` (core `sc_fg_psh_test`, Zhou, Fine & Laird 2013, extension of ADR-025), no longer the Grambsch-Therneau test on the censoring-weighted rows. No core change; the Python port of `time_effects()` (plan step R9) must follow R.

- (2026-12-02) New core functions `sc_power_events`, `sc_power_event_prob`, `sc_power_lakatos` (sample size and power) and `sc_roc_binary`, `sc_roc_cutoff` (binary ROC); bindings regenerated. R has `sample_size_surv()` and `power_surv()`; the Python port is pending (plan step R9).

- **Numerical change (2026-12-02), shared core:** `sc_frailty_lrt` returns p = 1 at statistic 0 (Self & Liang 1987, the 50:50 mixture), and `sc_turnbull` / `sc_tb_*` use the line search of Jongbloed (1998, eq. (3.1)); Turnbull estimates change only within the convergence tolerance. The Python functions that call them are not yet ported (plan step R9).

- (2026-12-02) Core changes that the port must follow from R: new `sc_cox_frailty_strata` (stratified frailty fit); `cw` (case weights) added to `sc_mlogit`, `sc_ipw_weights`, `sc_balance` and `sc_aiptw_cif` (numerical change in R: the g-formula and IPW of `adjusted_risk()` now apply the case weights of the outcome model). The Python bindings are regenerated; the Python functions are not yet ported (plan step R9).

- **Numerical change (2026-12-02), core:** `sc_assess` and `sc_assess_integrated` have the last arguments `cens_type`, `cens_p`, `cens_X`, `cens_strata` (0: censoring weights taken as known; 1 marginal Kaplan-Meier, 2 Kaplan-Meier within strata, 3 Cox model: the influence of the estimation of the censoring distribution is included, as R `assess(se = "estimated")`, now the R default). The Python port passes 0, 0, None, None and so keeps its numbers; it must follow R (default 1) when `assess` is ported (plan R9).

- **Numerical change (2026-12-02), shared core:** the weighted spline Cox calibration model uses Efron ties (as `survival::coxph(weights = )`) and, with case weights other than all 1, the grouped calibration table forms groups of about equal total weight; the Python port passes no weights yet, so Python results are unchanged.
- Core change of 2026-12-02 that the Python port must follow from R: `sc_assess`, `sc_assess_integrated`, `sc_concordance`, `sc_roc`, `sc_net_benefit`, `sc_smooth_calibration`, `sc_calibration` and `sc_ipcw_weights` take case weights `cw` (and, where a standard error is returned, `cluster`); `sc_smooth_calibration` also a grid of predicted risks. `survx.metrics` passes null for all of them, so its results are unchanged. The R arguments `weights`, `cluster`, `calibration_band` of `assess()` and `assess_register()` are part of the port.
- Core change of 2026-12-02: `sc_assess` has one more argument, `mask` (bits 1 Brier, 2 AUC, 4 calibration; 7 = all; `survx.metrics` passes 7), and `sc_roc` (ROC curve) is new; the port must follow `assess(measures = "roc" | "slope")` and `plot(what = )` from R.
- Core addition of 2026-12-02 that the Python port must follow from R: `sc_assess_integrated` (integrated Brier score of `assess(measures = "ibs")`), with the R arguments `cindex_method` and `tau` of `assess()`.
- Core additions of 2026-12-01 (R8) that the Python port must follow from R: `sc_aiptw_cif` (AIPTW; `adjusted_risk(method = "aiptw", censoring, augment)`), `sc_cox_frailty_ext` (counting-process rows and weights; `fg(... + frailty(id))` with class `FrailtyFit` slot `fg_cause`, `predict(type = "cif")`), and the R-level `risk_input()` / `assess()` (classes `SurvXRisk`, `RiskAssessment`). No numerical result of an existing function changed.

### Core (shared with R; Python gets it through the generated bindings)
* **New `sc_fg_psh_test`** (2026-12-03; `FineGrayModel::psh_parts` in `core/include/survcore/finegray.hpp`, `core/include/survcore/fg_psh.hpp`): score test of proportional subdistribution hazards (Zhou, Fine & Laird 2013) of a Fine-Gray fit; per column, per term and global; transforms identity, log, rank and weighted Kaplan-Meier; Schoenfeld-type residuals. One signature with every modifier of `sc_fg_fit` (entry, weights, offset, strata, censoring groups, censoring and entry models, cluster); with modifiers the covariance includes the estimation of the weights (extension, ADR-025). The score residuals of the scan, of the censoring-model engine and of the exact infinitesimal jackknife take an optional extended design (results without it unchanged). `robust_meat()` now calls the shared `score_residuals()` (same results). Bindings regenerated (181 functions). The Python port of `ph_test()` must take `fg` fits like R.
* **Numerical change (2026-12-03), core `sc_fg_fit` with `cens_model = 1`, delayed entry and case weights, and `sc_fg_tv_var` with case weights:** the rows of the influence are the derivative of the score in the multiplier of the case weight (they were the derivative per unit of weight), so a constant case weight leaves `var_robust`, `var_analytic` and `infl` unchanged. Unit weights and the other paths are unchanged. The Python port of `fg()` must give the same numbers as R.
* **New `sc_rmtl`** (`core/include/survcore/rmtl.hpp`): restricted mean time lost to a cause and its standard error for several horizons, delayed entry, three variance forms. `sc_rmtl` also returns the covariance between horizons, `sc_wald_quadratic` is the Wald quadratic form with its chi-square probability, and `sc_mvn_maxabs` the simulated distribution of max |Z| for a normal vector with a positive semi-definite correlation matrix (pivoted Cholesky; simultaneous critical value and p-value; seeds as the other bootstraps). Debt: the Python port of `rmtl()` and `rmtl_test()` (S7 class `RMTLFit` in R).
* **New `sc_pseudo_obs`, `sc_pseudo_gee` and `sc_pseudo_var_corrected`** (`core/include/survcore/pseudo.hpp`, ADR-017): exact jackknife pseudo-observations and the estimating equation with the sandwich variance. Bindings regenerated (160 functions). Port debt: `pseudo_glm()` (R `r/R/zzc-pseudo.R`).
* **New `sc_area_test`** (`core/include/survcore/area_test.hpp`): area-between-curves test of two cumulative incidence functions with a wild bootstrap, delayed entry allowed (Mack et al. 2026). Bindings regenerated (155 functions). No existing result changes. The Python port must offer `area_test` and `aj(test = "area")` like R.
* **Plan R8 step 3 (ADR-014):** new `sc_binreg_fit` (direct binomial regression of the cumulative incidence at one time with Cox censoring weights; `core/include/survcore/binreg.hpp`); bindings regenerated (152 functions). No existing result changes. The Python port must offer `cifreg_binom` like R.
* **Plan R8, new `sc_fg_tv_var`:** robust variance (and influence) of the Fine-Gray model with time-varying effects whose weights come from the Cox models of `sc_fg_fit` (`score_residuals_design` of `fg_cov_entry.hpp`; the design at event time t_j is x[src] * mult).
* **Plan R8, `time_effects()` for `fg` with a censoring model:** `sc_fg_expand_ext` has new arguments `strata`, `p_cens`, `Z_cens`, `p_trunc`, `Z_trunc`, `max_iter`, `tol` (after `entry_weights`); with `p_cens >= 1` the row weights come from the Cox models of `sc_fg_fit`. The influence of the case weights of `sc_fg_fit` with `p_trunc` is formed with prefix sums (same results, much faster).
* **Plan R8 step 2 (ADR-013 addendum):** `sc_fg_fit` has new arguments `p_trunc`, `Z_trunc` (after `Z_cens`) and outputs `trunc_beta`, `trunc_var`, `trunc_weight`; `sc_fg_fit_baseline` has `p_trunc`, `Z_trunc`. `cens_model = 1` now also works with delayed entry (new `fg_cov_entry.hpp`: Cox censoring model with entry, Cox entry model in reversed time, case weights `1/H`); not with model strata or censoring groups (-8). No existing result changes. The Python `fg` port must offer `truncation = ~ ...` like R.
* **Plan R8 step 1 (ADR-013):** `sc_fg_fit` and `sc_fg_fit_baseline` have new arguments `p_cens`, `Z_cens` (and `sc_fg_fit` the outputs `cens_beta`, `cens_var`) after `cens_model`; `cens_model = 1` is a Cox model for the censoring time (new `fg_cens_cox.hpp`), built without delayed entry. No existing result changes (`cens_model = 0`). The Python `fg` port must offer `censoring = ~ ...` like R.
* **Numerical change (R side, 2026-12-01):** the default `variance` of `fg` with delayed entry is `"analytic"` (was `"robust"`); the Python `fg` port must follow it. Core unchanged.
* **Plan R6:** `sc_fg_fit` fills `var_analytic` and `infl` (exact infinitesimal jackknife with entry, new `fg_ij.hpp`; Fine-Gray sandwich without entry); no result changed, `-8` for them is gone.
* **Numerical change (plan R5):** `sc_fg_fit` without delayed entry (`entry` NULL) runs the forward-backward scan (`finegray_scan.hpp`);
  `var_robust` there now includes the correction for the estimated censoring distribution of each group (before: weights treated
  as known). Estimates, model variance, log-likelihood and baseline unchanged to round-off. With entry nothing changes.
* **Numerical change: none** (results without an offset are bit-identical to before).
* `offset` argument (NULL = 0; a non-finite value is error code -2) added to the Cox core: `sc_coxph_ext`, `sc_coxph_ext_baseline`,
  `sc_coxph_resid`, `sc_coxph_score`, `sc_ph_test`, `sc_cox_frailty`, `sc_breslow_cumhaz`, `sc_subdist_cif`, `sc_linpred`,
  `sc_ph_predict`, `sc_csc_cif` (shared offset plus a K x n matrix of cause-specific offsets, summed in the core),
  `sc_cif_bootstrap` and `sc_compare_models3` (an offset there returns -8 until the Fine-Gray model has one).
* New `sc_fg_fit` and `sc_fg_fit_baseline` (frozen signatures of `docs/R3_SIGNATURES.md`), **built in R4** (entry or not, case
  weights, model strata, clusters, offset, censoring groups, both entry weights; `var_model` and `var_robust`). `var_analytic` and `infl`
  were built in R6 (`fg_ij.hpp`, 2026-12-01); only `cens_model` 1 (covariate-dependent censoring) still returns -8.
* New `sc_dfbeta` (dfbeta/dfbetas = score residuals times the inverse information); `sc_fg_fit` `infl` is exposed in R as `residuals(fg, "dfbeta")` (Python port: with `fg`, plan R9). Bindings: 150 functions.
* New `sc_fg_expand_ext`: the Fine-Gray data with delayed entry for case weights, censoring groups and both entry weights
  (`"zhang"`, `"geskus"`); `sc_fg_expand` is unchanged. Bindings: 149 functions.
* `sc_count_at_risk`, `sc_which_extreme` (moved from R, plan R1); `sc_elementwise` codes 42-48 and the formula functions
  (`sc_cut_breaks`, `sc_bincode`, `sc_scale`, `sc_poly_fit`, `sc_poly_predict`).
* Bindings: 149 functions (`python tools/gen_bindings.py`).

### Numerical change (R side; Python `fg` is not ported yet)
* `fg(entry_weights = "zhang")` is the default with delayed entry: identical to the Geskus weights without ties, slightly
  different with ties (see `r/NEWS.md`). The core functions `sc_fg_expand_ext` and `sc_fg_fit` implement both.

### Python formula layer
* Functions inside formulas: `round`, `floor`, `ceiling`, `pmin`, `pmax`, `ifelse`, `cut`, `scale`, `poly`, `interaction`,
  `droplevels` (compared with R 4.6: all golden cases agree).
* `offset()` in a formula is an error, with the same text as R, **until the Python `cox`, `csc` and `fg` are ported**.

### Debt: R features that Python must follow (ADR-009; P13)
* `offset()` in `cox`, `csc` and `fg`; `cause_offset` of `csc`; the formula layer must return the same offset vector as R
  (`.sx_frame`) and evaluate it on new data (every variable must be in `newdata`).
* `fg(weights, strata(), cluster(), offset(), censoring_strata, entry_weights)` as in R (plan R4): every argument, default,
  error and the printed text of `r/R/finegray.R`; `predict` per stratum with the offset of the new rows.
* `cif_data` / `cif_plot` with an offset: new data carry their own offsets, the typical profile uses the mean offset, the
  marginal curve the offsets of the sample, `type = "unadjusted"` ignores them.
* `cif_data` / `cif_plot` for `fg()` models with weights, strata, clusters, offset and censoring groups (R: same rules; curves from
  the baseline of every model stratum, bootstrap resamples clusters).
* `time_effects` with `offset()` (cox, csc, fg) and with fg weights, strata, cluster, censoring groups (R: same rules).
* `ph_test` / `sc_ph_test`: new argument `efron` (Efron's risk-set moments for tied events) and event weights in the score test, so that the
  statistics equal `survival::cox.zph` with ties and weights (numerical change in R; bindings regenerated).
* `adjusted_risk` bootstrap: case weights travel with the resampled rows (bug fix in R, same behaviour to port).
* `cox()` with `frailty()` and an offset.
* R now has `time_effects()` with an offset (done); `compare_models`/`model_scan`/`cv_compare` accept strata, cluster and offset in R (models that cannot, e.g. `directcif`, are left out with a warning); `SX_compare3` still returns -8 for an offset (R uses its own path).
- **Python debt (2026-12-01, landmark supermodel, binomial):** `landmark(model = "binom")` with class `LandmarkSuperBinFit` (a `cifreg_binom` fit; time counted from the landmark, `horizon` required), `predict(newdata, landmark, type)`; `landmark(variance = )` is passed on to the model for `model != "aj"`. No new core function (uses `sc_landmark_stack` and `sc_binreg_fit`).
- **Python debt (2026-12-01, landmark supermodel):** `landmark(model = "fg", cause, landmark_effect)` with class `LandmarkSuperFit` and `predict(newdata, landmark, times)` (core `sc_landmark_stack` is already in the bindings).
- **Python debt (2026-12-01, R8 landmark):** `landmark()` (landmark Aalen-Johansen, `sc_landmark_select`) must be ported with class `LandmarkFit` (print, summary, predict, as_data_frame, plot), arguments `landmarks`, `horizon`, `level`.
- **Python debt (2026-12-01, R8 landmark):** `aj()` gains `variance = ("greenwood", "aalen", "ij")` and delayed entry (`sc_aalen_johansen_ext`); the port of `aj` and `landmark` must carry both, the slots `entry` and `variance`, and no Gray's test with entry.

* 2026-12-02, references (shared with R): pages of Bang & Robins (2005) corrected to 962-972; duplicate Wilks (1938) removed; core source comments cite checked equation numbers (no numerical change).

* 2026-12-02, shared core: `sc_concordance` accepts `uno` = 2 or 3 (bit 2: a control censored at the time of a case is not compared, Wolbers et al. 2014 eq. 3.4); the port of `cindex`/`assess` must include the R argument `tied_censoring` / `cindex_tied_censoring`. No change for `uno` = 0 or 1.
* Core: new `sc_sim_censor` and `sc_sim_apply_censor` (censoring mechanisms of `sim_surv()`, bindings generated); no change of existing results. The port waits for plan step R9.


## Core speed (2026-12-22)

* The Hessian accumulation of the parametric models in the shared core is faster (no change of any value).
