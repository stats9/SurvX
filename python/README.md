# survx

[![PyPI](https://img.shields.io/pypi/v/survx.svg)](https://pypi.org/project/survx/)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24255827-blue.svg)](https://doi.org/10.5281/zenodo.24255827)

**Survival analysis, competing risks, prediction and trial design in Python.** survx is the Python front end of
[SurvX](https://github.com/stats9/SurvX): the same C++ core as the R package and a complete port of it, with the same 105 functions, arguments, defaults,
results and printed output. R is not needed.

- **From the first curve to the validated prediction in one package:** Kaplan-Meier and Aalen-Johansen, Cox, cause-specific and Fine-Gray models, parametric and cure models, adjusted
  risks, Brier score, AUC, calibration and decision curves, forests, trial design, simulation with known truth.
- **Checked:** compared with lifelines, scikit-survival, statsmodels, comprisk, pycmprsk and others ([below](#comparison-with-other-packages)), and with the R package: 630 numbers of two complete
  analyses, largest relative difference 4e-11.
- **Fast:** a Fine-Gray model with a robust variance for 50,000 subjects takes about 0.05 seconds, a Cox model 0.02 seconds.
- **Cited:** `fit` prints the methods it used, `survx.sx_references(fit)` gives the full references.

## Installation

Python 3.12 or later. Wheels for Windows, macOS (Intel and Apple silicon) and Linux (x86_64 and ARM) are on [PyPI](https://pypi.org/project/survx/); no compiler is needed.

```sh
pip install survx

# with data frames, figures and the scikit-learn interface
pip install "survx[pandas,plot,sklearn]"

# development version from GitHub (needs a C++17 compiler: Visual Studio Build Tools on Windows, xcode-select --install on macOS, g++ on Linux)
pip install "git+https://github.com/stats9/SurvX.git#subdirectory=python"
```

Only NumPy is required; figures need matplotlib, `to_frame()` needs pandas, `survx.sklearn` scikit-learn. `survx.show_versions()` prints what is installed.

## Quick start

```python
import pandas as pd
import survx

m = pd.read_csv("https://raw.githubusercontent.com/stats9/SurvX/main/python/docs/data/mgus2.csv")
progressed = m["pstat"] == 1
m["time"] = m["ptime"].where(progressed, m["futime"])                    # months
m["status"] = progressed.where(progressed, 2 * m["death"]).astype(int)   # 0 censored, 1 progression, 2 death
m["age"], m["hgb"] = m["age"] - 70, m["hgb"] - 13
d = m.loc[m["time"] > 0, ["time", "status", "sex", "age", "hgb", "mspike"]].dropna()

print(survx.aj("Event(time, status) ~ sex", d))                 # Aalen-Johansen and Gray's test
fit = survx.csc("Event(time, status) ~ sex + age + hgb + mspike", d)   # a Cox model for the rate of every cause
print(fit)                                                      # report for clinical readers
patients = pd.DataFrame({"sex": ["F", "M"], "age": 0, "hgb": 0, "mspike": 1})
print(fit.predict(patients, times=[60, 120], cause=1))          # absolute risks of progression
survx.cif_plot(fit, newdata=patients, labels=["female", "male"]).save("risks.pdf")
print(survx.compare_models("Event(time, status) ~ sex + age + hgb + mspike", d, times=[50, 100], rng=1))
```

`Event(time, status)` is the response: 0 for a censored time, 1, 2, ... for the kinds of event; `entry=` adds delayed entry. Formulas are those of R, with `factor()`,
interactions, `log()`, `I()`, splines `ns()` and `bs()`, and the terms `strata()`, `cluster()`, `offset()` and `frailty()`. Data may be a dict of columns, a pandas or a polars data frame.

Results are objects with the methods `summary()`, `coef()`, `confint()`, `predict()`, `plot()`, `to_frame()` and others; `plot()` returns a figure with `save()`.
Functions that draw random numbers take a required keyword `rng`: an integer `0 <= rng < 2**64` or a `numpy.random.Generator`; there is no hidden seed.

## Guides

19 Jupyter notebooks are part of the package, each starting from a question:

```python
survx.guide()                                       # the list
survx.guide("overview")                             # opens it in the browser
survx.guide("overview", folder="survx-guides")      # copies the notebook with its data, to be run and changed
```

| Guide | Question |
| --- | --- |
| [`overview`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/overview.ipynb) | What does SurvX do, and why? |
| [`group-effect`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/group-effect.ipynb) | Does a group or treatment change survival? |
| [`absolute-risk`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/absolute-risk.ipynb) | Absolute risk when events compete |
| [`directcif`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/directcif.ipynb) | A parametric model of the incidence of every cause |
| [`adjusted-effect`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/adjusted-effect.ipynb) | The adjusted effect of a treatment |
| [`prediction`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/prediction.ipynb) | How good is the prediction for a new patient? |
| [`marker-accuracy`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/marker-accuracy.ipynb) | How accurate is a marker? |
| [`incomplete-data`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/incomplete-data.ipynb) | Incomplete data: delayed entry, intervals, clusters |
| [`beyond-follow-up`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/beyond-follow-up.ipynb) | Beyond the follow-up: parametric and cure models |
| [`many-covariates`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/many-covariates.ipynb) | Many covariates and non-linear effects |
| [`trial-design`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/trial-design.ipynb) | Designing a trial |
| [`known-truth`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/known-truth.ipynb) | Data with known truth |
| [`simulation-studies`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/simulation-studies.ipynb) | Evaluating a method by simulation |
| [`model-choice`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/model-choice.ipynb) | Which model should I use, and what does each variable add? |
| [`changing-effect`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/changing-effect.ipynb) | When an effect changes over time |
| [`monitoring`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/monitoring.ipynb) | Monitoring a trial and changing it on the way |
| [`other-packages`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/other-packages.ipynb) | Coming from lifelines, scikit-survival or R |
| [`scikit-learn`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/scikit-learn.ipynb) | Survival models in scikit-learn pipelines |
| [`validation`](https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/validation.ipynb) | How was the package validated? |

`help(survx)` has a table from questions to functions, `help(survx.fg)` the help of a function.

## Functions

<!-- table: functions -->
### Outcomes and data

| Function | Purpose |
| --- | --- |
| `Event()` | response of every model: `time`, `status`, optional `entry` (delayed entry) |
| `Interval()` | response for interval-censored times (left, right, and exact times mixed) |

### Estimation and tests without a model

| Function | Purpose |
| --- | --- |
| `km()` | Kaplan-Meier curves, Greenwood intervals, median with limits, log-rank test, simultaneous bands |
| `aj()` | Aalen-Johansen cumulative incidence of every cause, intervals, Gray's test, bands |
| `rmst()`, `rmtl()` | restricted mean survival time; restricted mean time lost to a cause |
| `hazard_np()`, `hazard_plot()` | Nelson-Aalen and kernel-smoothed hazard |
| `turnbull()` | Turnbull NPMLE for interval-censored data, bootstrap bands, group tests |
| `logrank_test()`, `gray_test()` | K-sample log-rank (G-rho, stratified) and Gray tests |
| `pepe_mori_test()`, `fixed_time_test()`, `area_test()`, `rmtl_test()` | further tests of cumulative incidence curves |
| `landmark()` | landmark Aalen-Johansen estimates |

### Regression models

| Function | Purpose |
| --- | --- |
| `cox()` | Cox model: Efron/Breslow ties, `strata()`, `cluster()`, `offset()`, `frailty()`, delayed entry, `tt()` time-varying coefficients, weights |
| `tt_effect()`, `time_effects()` | hazard ratio over time; detect time-varying effects, choose their form, refit |
| `csc()` | cause-specific hazards (Cox or parametric) and the cumulative incidences they imply |
| `fg()`, `fg_path()` | Fine-Gray model with delayed entry, weights, strata, clusters, offsets; penalised Fine-Gray (LASSO, ridge, elastic net, SCAD, MCP) |
| `parsurv()` | parametric survival: exponential, Weibull, Gompertz, log-normal, log-logistic, generalized gamma, piecewise exponential, Royston-Parmar; PH or AFT |
| `cure()` | mixture and non-mixture cure models |
| `directcif()` | direct parametric regression of the cumulative incidence (Jeong and Fine) |
| `cifreg_binom()`, `pseudo_glm()` | binomial regression at a fixed time, or of all causes at several times with risk, odds or subdistribution hazard ratios of an exposure; regression on pseudo-observations |
| `frailty(id)` in the formula | shared gamma frailty term for `cox()`, `parsurv()` and `fg()` |

### Checking a model

| Function | Purpose |
| --- | --- |
| `ph_test()` | test and plot of proportional hazards |
| `fit.residuals()` | martingale, deviance, Cox-Snell, Schoenfeld residuals |
| `cum_resid_test()`, `link_test()` | cumulative-residual check and link test of a direct model |
| `dist_plot()` | choose a distribution; check a fitted one |
| `fit.anova()`, `fit.AIC()`, `fit.BIC()` | nested-model tests and information criteria |

### Prediction and its quality

| Function | Purpose |
| --- | --- |
| `fit.predict()`, `cif_data()`, `cif_plot()` | absolute risks and cumulative incidence curves for chosen patients, with intervals |
| `brier_score()`, `auc_t()`, `calibration()` | IPCW Brier score, time-dependent AUC, calibration (O/E, ICI, E50, E90) with standard errors |
| `cindex()` | Harrell and Uno concordance; Wolbers with competing risks |
| `decision_curve()` | net benefit |
| `assess()`, `risk_input()`, `assess_register()` | evaluate predicted risks from any source |
| `compare_models()`, `sx_model()`, `model_scan()`, `model_guide()` | cross-validated comparison, automatic scan of suitable models, guide to the choice |
| `term_value()` | what a term adds to a model (change of fit, prediction and estimates) |
| `cif_coherent()`, `predictive_bound()` | coherent incidences from separate models; lower predictive bounds |

### ROC analysis

| Function | Purpose |
| --- | --- |
| `roc_curve()`, `roc_compare()`, `roc_reg()` | ROC curves and AUC for survival, competing-risks and binary outcomes; comparison; covariate-adjusted ROC |
| `roc_multiclass()`, `roc_power()` | AUC for several classes; sample size and power for an AUC |

### Causal questions

| Function | Purpose |
| --- | --- |
| `adjusted_risk()` | adjusted risks and contrasts: standardisation, IPW, AIPTW, bootstrap; for all subjects, the treated, the controls, or by overlap and matching weights |
| `separable_effects()` | separable direct and indirect effects with competing events |
| `causal_forest()`, `average_effect()` | effects of a treatment that differ between subjects |

### Forests

| Function | Purpose |
| --- | --- |
| `rforest()` | random forests for survival, competing risks and other outcomes |
| `importance()`, `min_depth()`, `partial_dependence()`, `proximity()` | importance, minimal depth, partial dependence, proximities |
| `forest_tree()`, `representative_tree()` | one tree, the representative tree |

### Trial design

| Function | Purpose |
| --- | --- |
| `sample_size_surv()`, `power_surv()` | sample size and power for survival and competing-risks comparisons |
| `gs_design()`, `gs_monitor()`, `gs_rci()`, `gs_derived()`, `monitor_plot()` | group-sequential design, monitoring, repeated confidence intervals |
| `cond_power()`, `cp_futility()`, `curtail_bounds()` | conditional power, futility levels, stochastic curtailment |
| `adaptive_design()`, `adaptive_analysis()`, `adaptive_inference()`, `adaptive_crp()`, `adaptive_logrank()`, `cond_error()`, `adaptive_plot()` | two-stage adaptive designs and their analysis |

### Simulation with known truth

| Function | Purpose |
| --- | --- |
| `sim_surv()` | simulate survival and competing-risks data; the true curves are returned |
| `cens_*()`, `sim_normal()`, `sim_binary()`, ..., `sim_trial()` | censoring, covariates, accrual and calendar time |
| `sim_describe()`, `fit.simulate()` | describe a simulated data set; new event times from a fitted model |
| `sim_study()`, `expand_scenarios()` | scenarios against methods, with bias, coverage and Monte Carlo errors |

### Reporting

| Function | Purpose |
| --- | --- |
| `sx_references()`, `methods_used()` | full references and the settings of a result |
| `estimates()`, `report()` | coefficient tables; HTML report of a result |
<!-- end of table -->

Also: `survx.guide()`, `survx.show_versions()`, `assess_registered()`, `assess_unregister()`.

## scikit-learn

With scikit-learn (optional), the regression models work in pipelines, cross-validation and grid search:

```python
from sklearn.model_selection import GridSearchCV
from survx.sklearn import PenalizedFineGray, brier_scorer, make_outcome

y = make_outcome(time, status)                    # 0 censored, 1, 2, ... the causes; also delayed entry
search = GridSearchCV(PenalizedFineGray(select="bic"), {"penalty": ["lasso", "scad"]}, scoring=brier_scorer(3)).fit(X, y)
search.best_estimator_.model_                     # the fitted model of fg_path() with all its methods
```

## Comparison with other packages

A tick is a call that was run on a small data set; an empty cell means that no public function for the task was found in the named version. The packages have other strengths that are not
tasks of this table, and the last rows name what survx does not do. Special packages have single tasks as well: dcurves (decision curves), zepid, causallib, econml and pytmle
(causal effects, pytmle also with competing risks), gsdesign (group-sequential designs).

<!-- table: features Python -->
| Task | **survx** | lifelines | scikit-survival | statsmodels | surpyval | comprisk | pycmprsk |
| --- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Kaplan-Meier estimate and log-rank test | ✓ | ✓ | ✓ | ✓ | ✓ |  |  |
| Cox regression | ✓ | ✓ | ✓ | ✓ | ✓ |  |  |
| &nbsp;&nbsp;with a shared frailty | ✓ |  |  |  | ✓ |  |  |
| Parametric survival regression | ✓ | ✓ |  |  | ✓ |  |  |
| Interval-censored times | ✓ | ✓ |  |  | ✓ |  |  |
| Mixture cure model with covariates | ✓ |  |  |  | ✓ |  |  |
| Cumulative incidence (Aalen-Johansen) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Gray's test | ✓ |  |  |  | ✓ | ✓ | ✓ |
| Cause-specific Cox models | ✓ |  |  |  | ✓ | ✓ |  |
| Fine-Gray regression | ✓ |  |  |  | ✓ | ✓ | ✓ |
| &nbsp;&nbsp;with delayed entry | ✓ |  |  |  | ✓ |  |  |
| &nbsp;&nbsp;with a lasso penalty | ✓ |  |  |  | ✓ | ✓ |  |
| Direct parametric model of the incidence | ✓ |  |  |  |  |  |  |
| Adjusted (standardised) absolute risks with competing risks | ✓ |  |  |  |  |  |  |
| Brier score and AUC with competing risks | ✓ |  |  |  | ✓ | ✓ |  |
| Calibration with competing risks | ✓ |  |  |  |  | ✓ |  |
| Decision curve with competing risks | ✓ |  |  |  |  |  |  |
| Random forest for competing risks | ✓ |  |  |  | ✓ | ✓ |  |
| Causal survival forest | ✓ |  |  |  |  |  |  |
| Group-sequential design | ✓ |  |  |  | ✓ |  |  |
| Adaptive two-stage design with its analysis | ✓ |  |  |  |  |  |  |
| Guidance on the choice of a model | ✓ |  |  |  |  |  |  |
| Simulation that returns the true incidences | ✓ |  |  |  |  |  |  |
| Multi-state models beyond competing risks |  |  |  |  | ✓ |  |  |
| Recurrent events |  |  |  |  | ✓ |  |  |

Versions: survx 1.0.0 (compared before its release, then numbered 0.1.0), lifelines 0.30.3, scikit-survival 0.28.0, statsmodels 0.15.0, surpyval 0.34, comprisk 0.13.1, pycmprsk 1.0.0.
<!-- end of table -->

**Accuracy and speed** against the published packages with the same method. The difference is the largest absolute one over all sizes and quantities (estimates, standard errors, statistics); the
times are for the largest data set of the comparison (one desktop computer, Windows, Python 3.14).

<!-- table: accuracy Python -->
| Function | Package | Largest difference | n | survx (ms) | Package (ms) | Times faster |
| --- | --- | :-: | :-: | :-: | :-: | :-: |
| `km()` | lifelines | 7e-14 | 50,000 | 9.0 | 29.1 | 3.2 |
| `km()` | scikit-survival | 0 | 50,000 | 8.8 | 56.5 | 6.4 |
| `km()` | statsmodels | 4e-14 | 50,000 | 8.5 | 1.7 | 0.2 |
| `rmst()` | lifelines | 3e-13 | 50,000 | 1.4 | 28.7 | 20 |
| `logrank_test()` | lifelines | 3e-14 | 50,000 | 5.0 | 105.3 | 21 |
| `logrank_test()` | scikit-survival | 9e-13 | 50,000 | 5.4 | 983.8 | 182 |
| `logrank_test(strata=)` | statsmodels | 3e-13 | 50,000 | 5.5 | 15.8 | 2.9 |
| `gray_test()` | pycmprsk | 9e-15 | 50,000 | 10.3 | 44.4 | 4.3 |
| `cox()` | lifelines | 2e-08 | 50,000 | 24.0 | 2,106.3 | 88 |
| `cox()` | scikit-survival | 9e-15 | 50,000 | 24.4 | 1,923.8 | 79 |
| `cox()` | statsmodels | 9e-09 | 50,000 | 24.2 | 10,427.1 | 431 |
| `cox()`, delayed entry | lifelines | 1e-08 | 5,000 | 3.4 | 1,508.6 | 444 |
| `csc()` | comprisk | 2e-10 | 50,000 | 30.6 | 79.2 | 2.6 |
| `fg()` | comprisk | 7e-10 | 50,000 | 47.1 | 200.8 | 4.3 |
| `fg()` | pycmprsk | 9e-11 | 5,000 | 4.5 | 12,022.9 | 2,672 |
| `aj()` | scikit-survival | 6e-17 | 50,000 | 39.2 | 161.5 | 4.1 |
| `parsurv()`, Weibull | lifelines | 5e-06 | 50,000 | 39.0 | 217.7 | 5.6 |
| `parsurv()`, log-normal | lifelines | 1e-05 | 50,000 | 40.1 | 1,007.8 | 25 |
| `turnbull()` | lifelines | 3e-06 | 1,000 | 0.5 | 12.1 | 24 |
| `pseudo_glm()` | survml | 1e-06 | 2,000 | 9.7 | 2,741.3 | 283 |
| `cindex()` | scikit-survival | 0 | 5,000 | 0.6 | 108.0 | 180 |
| `cindex()`, causes | comprisk | 0 | 50,000 | 8.6 | 9.9 | 1.2 |
| `brier_score()` | comprisk | 2e-15 | 50,000 | 16.5 | 29.6 | 1.8 |
| `auc_t()` | comprisk | 1e-13 | 50,000 | 19.5 | 30.3 | 1.6 |
| `calibration()` | comprisk | 3e-15 | 50,000 | 3.2 | 111.9 | 35 |
| `decision_curve()` | dcurves | 1e-14 | 5,000 | 0.9 | 1,784.7 | 1,983 |
| `roc_curve()` | scikit-survival | 8e-14 | 50,000 | 20.8 | 261.3 | 13 |
| `roc_curve()`, binary | scikit-learn | 8e-15 | 50,000 | 5.8 | 7.5 | 1.3 |
| `gs_design()` | gsdesign | 1e-16 | 30 | 4.6 | 9.3 | 2 |
<!-- end of table -->

Where the numbers differ, the reason was shown by a separate calculation:

<!-- table: differences Python -->
| Function | Package | Largest difference | Reason |
| --- | --- | :-: | --- |
| `aj()` | lifelines | 2e-02 | lifelines moves tied times by random amounts |
| `aj(variance = "aalen")` | comprisk | 9e-04 | comprisk uses the variance for data without ties also with ties |
| `cox(robust = True)` | lifelines | 3e-04 | the robust variance of lifelines ignores tied times; equal without ties |
| `fixed_time_test()` | lifelines | 5e-04 | lifelines tests log(-log S), SurvX the difference of S |
| `brier_score()` | scikit-survival | 3e-03 | censoring weights at the event time instead of just before it; equal when the events are moved 1e-6 earlier |
| `auc_t()` | scikit-survival | 4e-04 | as for the Brier score |
| `cindex()`, causes | pycrr | 4e-03 | pycrr counts every subject with the same time as a later one |
| `brier_score()`, causes | pycrr | 1e-01 | pycrr leaves out the subjects with a competing event |
| `gray_test()` | pycrr | 1e-01 | another statistic than that of Gray (1988) |
<!-- end of table -->

The comparison with R packages is in the [README of SurvX](https://github.com/stats9/SurvX#comparison-with-other-packages).

## Limits

- Recurrent events and general multi-state models are not covered.
- Random forests are not the same computation as those of other packages (other random trees).
- Collinear covariates are refused with a message; no coefficient is dropped silently.

## License and citation

GPL (>= 3). Ezzatabadipour, H. (2026). *SurvX: Survival Analysis, Competing Risks, Prediction and Trial Design*. <https://doi.org/10.5281/zenodo.24255827>. Problems: <https://github.com/stats9/SurvX/issues>.
