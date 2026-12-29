# SurvX

<!-- badges: start -->
[![Ubuntu](https://github.com/stats9/SurvX/actions/workflows/check-ubuntu.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/check-ubuntu.yaml)
[![Ubuntu R-devel](https://github.com/stats9/SurvX/actions/workflows/check-ubuntu-devel.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/check-ubuntu-devel.yaml)
[![macOS](https://github.com/stats9/SurvX/actions/workflows/check-macos.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/check-macos.yaml)
[![Windows](https://github.com/stats9/SurvX/actions/workflows/check-windows.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/check-windows.yaml)
[![CRAN check](https://github.com/stats9/SurvX/actions/workflows/check-cran.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/check-cran.yaml)
[![Python](https://github.com/stats9/SurvX/actions/workflows/python.yaml/badge.svg)](https://github.com/stats9/SurvX/actions/workflows/python.yaml)
[![PyPI](https://img.shields.io/pypi/v/survx.svg)](https://pypi.org/project/survx/)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24255827-blue.svg)](https://doi.org/10.5281/zenodo.24255827)
[![License: GPL (>= 3)](https://img.shields.io/badge/license-GPL%20(%3E%3D%203)-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Survival analysis, competing risks, prediction and trial design in R (`SurvX`) and in Python (`survx`), with every
result traced to the literature and checked against the established reference packages.**

SurvX answers the questions that time-to-event data raise (does a treatment change survival, how likely is each
kind of event for this patient, how good is the prediction, how large must the trial be) with one formula
interface, one style of output and one numerical engine. The engine is a C++17 core without external libraries, and both languages call it:
the 105 functions have the same names, arguments, defaults and printed output, and give the same numbers. In R the results are
[S7](https://rconsortium.github.io/S7/) objects with the usual generics (`print`, `summary`, `coef`, `vcov`, `confint`, `predict`, `plot`, `AIC`, `update`, ...);
in Python these are methods (`fit.summary()`, `fit.predict()`, `fit.plot()`, ...).

| | R | Python |
| --- | --- | --- |
| Package | `SurvX` | `survx` |
| Install | [from GitHub](#r) (CRAN: planned) | [from PyPI](#python): `pip install survx` |
| Introduction | `vignette("overview", "SurvX")` | `survx.guide("overview")` |
| Guides | [18 vignettes](#vignettes-and-notebooks) | [19 Jupyter notebooks](#vignettes-and-notebooks) |
| Help | `?fg`; table from questions to functions: `?SurvX` | `help(survx.fg)`; table from questions to functions: `help(survx)` |

## What is in it

| Area | What you get |
| --- | --- |
| **One event or competing events** | Kaplan-Meier and Aalen-Johansen estimators with log-rank, Gray and further tests; restricted mean survival time and restricted mean time lost |
| **Regression** | Cox (strata, delayed entry, time-varying coefficients, weights, clusters, frailty, offsets), cause-specific Cox, Fine-Gray (delayed entry, weights, strata, clusters, offsets, penalties), parametric PH and AFT models, cure models, interval-censored data |
| **Direct models of the cumulative incidence** | the parametric models of Jeong and Fine for the incidence of every cause, three links, three estimators, with a check of the fit |
| **Prediction** | absolute risks for new patients, Brier score, time-dependent AUC and ROC curves, calibration, concordance, decision curves, cross-validated model comparison and an automatic scan of suitable models, random survival and competing-risks forests |
| **Causal questions** | adjusted risks by standardisation, weighting or both (AIPTW), separable direct and indirect effects, causal forests |
| **Trial design** | sample size and power, group-sequential and adaptive designs with their analysis |
| **Simulation with known truth** | a simulator of survival and competing-risks data whose true curves are known, and a driver for simulation studies |
| **Reporting** | every printed result ends with the methods it used; `sx_references()` gives the full references; every help page says when to use the function, how to read the result and how to check its assumptions |

## Why SurvX

- **Right answers.** Each estimator was compared with the reference implementation of the same method: 22 tasks on the 36 real data sets that ship with the R
  packages, and 29 comparisons with the [Python packages](#python-accuracy-and-speed). Differences are at the level of the arithmetic (1e-13 for closed-form
  estimators) or of the convergence of the optimiser, or they are explained.
- **The same in R and Python.** 630 numbers of two complete analyses were computed in both languages; the largest relative difference is 4e-11.
- **Fast.** For most competing-risks, parametric, frailty and prediction tasks the same fit takes a small part of the time of the reference; a Fine-Gray model with a
  robust variance for 100,000 subjects takes 0.06 seconds. A few tasks are not faster; the [tables](#comparison-with-other-packages) show them.
- **Cited.** Every estimator, variance and test has a published source, named in the output and in `sx_references()`. Anything
  beyond the literature is marked as such ([Methods original to SurvX](#methods-original-to-survx)).
- **Stable.** Invalid input stops with a message that names the argument; collinear covariates are refused, not silently
  dropped; the results do not depend on the order of rows.
- **Methods that are hard to find elsewhere.** Direct parametric regression of the cumulative incidence, the Fine-Gray
  variance under delayed entry by the infinitesimal jackknife, and the choice of a time-varying form with a bootstrap of the whole
  selection are not available in the other packages we know ([details](#what-is-only-in-survx)).

---

## Contents

- [Installation](#installation): [R](#r), [Python](#python)
- [Quick start](#quick-start): [R](#quick-start-in-r), [Python](#quick-start-in-python)
- [All functions](#all-functions)
- [Comparison with other packages](#comparison-with-other-packages): [what each package offers](#what-each-package-offers), [R](#r-accuracy-and-speed), [Python](#python-accuracy-and-speed)
- [What is only in SurvX](#what-is-only-in-survx)
- [Vignettes and notebooks](#vignettes-and-notebooks)
- [Figures](#figures)
- [The direct models](#the-direct-models)
- [Interpreting the output](#interpreting-the-output)
- [Cumulative incidence plots](#cumulative-incidence-plots)
- [Comparing prediction models](#comparing-prediction-models)
- [Objects and methods](#objects-and-methods)
- [Methods and references by function](#methods-and-references-by-function)
- [Methods original to SurvX](#methods-original-to-survx)
- [R and Python side by side](#r-and-python-side-by-side)
- [Limits](#limits)
- [Citation](#citation) and [License](#license)

---

## Installation

### R

```r
# development version from GitHub (needs a C++17 compiler: Rtools on Windows, Xcode command line tools on macOS)
# install.packages("remotes")
remotes::install_github("stats9/SurvX", subdir = "r", build_vignettes = TRUE)

# from CRAN, once the package is accepted there
# install.packages("SurvX")
```

The only required R package is S7 (>= 1.0.1). survival, cmprsk, riskRegression, flexsurv and others are optional: they
supply data for the examples and are the references of the tests. ggplot2 is needed only for `engine = "ggplot2"` and `autoplot()`.
From a source archive: `R CMD INSTALL SurvX_<version>.tar.gz`.

### Python

Python 3.12 or later. Wheels for Windows, macOS (Intel and Apple silicon) and Linux (x86_64 and ARM) are on [PyPI](https://pypi.org/project/survx/); no compiler is needed.

```sh
pip install survx

# with data frames, figures and the scikit-learn interface
pip install "survx[pandas,plot,sklearn]"

# development version from GitHub (needs a C++17 compiler: Visual Studio Build Tools on Windows, xcode-select --install on macOS, g++ on Linux)
pip install "git+https://github.com/stats9/SurvX.git#subdirectory=python"
```

Only NumPy is required. Data may be a dict of columns, a pandas or a polars data frame; figures need matplotlib. Check the installation with
`python -c "import survx; survx.show_versions()"`, and start with `survx.guide()`.

## Quick start

The examples use the `mgus2` data of the survival package: 1,384 patients with monoclonal gammopathy, followed for progression to a plasma cell
malignancy (cause 1) or death without progression (cause 2).

### Quick start in R

```r
library(SurvX)
m <- survival::mgus2
m$time   <- ifelse(m$pstat == 0, m$futime, m$ptime)            # months
m$status <- ifelse(m$pstat == 0, 2L * m$death, 1L)            # 0 censored, 1 progression, 2 death
d <- na.omit(data.frame(time = m$time, status = m$status, sex = m$sex,
                        age = m$age - 70, hgb = m$hgb - 13, mspike = m$mspike))
d <- d[d$time > 0, ]

aj(Event(time, status) ~ sex, d)                                # Aalen-Johansen and Gray's test
fit <- csc(Event(time, status) ~ sex + age + hgb + mspike, d)  # a Cox model for the rate of every cause
fit                                                             # report for clinical readers
patients <- data.frame(sex = c("F", "M"), age = 0, hgb = 0, mspike = 1)
predict(fit, patients, times = c(60, 120), cause = 1)           # absolute risks of progression
cif_plot(fit, newdata = patients, labels = c("female", "male"))
compare_models(Event(time, status) ~ sex + age + hgb + mspike, d, times = c(50, 100), seed = 1)
```

### Quick start in Python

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

### The response and the covariates

`Event(time, status)` is the response. `status` is 0 for a censored observation and 1, ..., K for the cause of failure; with K = 1 this is
ordinary survival data. **Covariates** work as in `lm()` and `survival::coxph()`: factor and character columns become indicator
columns with the first level as reference, interactions and transformations (`a * b`, `log(x)`, `I(x^2)`) work, and a categorical variable
stored as numbers must be wrapped as `factor(x)`. `predict()` takes a data frame with the original columns. For the direct models, centre continuous
covariates so that the baseline is the incidence of a typical patient.

## All functions

The functions have the same names in R and Python (`survx.km()`, `survx.fg()`, ...); what is a method in Python is listed under
[R and Python side by side](#r-and-python-side-by-side). Every function has a help page with the sections *when to use it*, *arguments*, *how to read the result*, *how to check the assumptions*,
*examples* and *references*. `?SurvX` has a table from research questions to functions.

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
| `directcif()` | direct parametric regression of the cumulative incidence (Jeong and Fine), see [The direct models](#the-direct-models) |
| `cifreg_binom()`, `pseudo_glm()` | binomial regression at a fixed time, or of all causes at several times with risk, odds or subdistribution hazard ratios of an exposure; regression on pseudo-observations |
| `frailty()` | shared gamma frailty term for `cox()`, `parsurv()` and `fg()` |

### Checking a model

| Function | Purpose |
| --- | --- |
| `ph_test()` | test and plot of proportional hazards |
| `residuals()` | martingale, deviance, Cox-Snell, Schoenfeld residuals |
| `cum_resid_test()`, `link_test()` | cumulative-residual check and link test of a direct model |
| `dist_plot()` | choose a distribution; check a fitted one |
| `anova()`, `AIC()`, `BIC()` | nested-model tests and information criteria |

### Prediction and its quality

| Function | Purpose |
| --- | --- |
| `predict()`, `cif_data()`, `cif_plot()` | absolute risks and cumulative incidence curves for chosen patients, with intervals |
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
| `sim_censoring`, `sim_covariates`, `sim_trial()` | censoring, covariates, accrual and calendar time |
| `sim_describe()`, `simulate_fit()` | describe a simulated data set; new event times from a fitted model |
| `sim_study()`, `expand_scenarios()` | scenarios against methods, with bias, coverage and Monte Carlo errors |

### Reporting

| Function | Purpose |
| --- | --- |
| `sx_references()`, `methods_used()` | full references and the settings of a result |
| `estimates()`, `report()` | coefficient tables; HTML report of a result |

Methods and figures common to all classes: `?"SurvX-methods"` and `?"SurvX-figures"`.

## Figures

All plots exist in base graphics and ggplot2, use a colour-blind-safe palette, distinguish groups by line type and symbol too,
and every layer and text (title, subtitle, axis labels, caption) can be switched off or replaced.

<p align="center"><img src="man/figures/cif_profiles.png" width="85%" alt="Cumulative incidence of progression and death for a female and a male patient from the direct Gompertz PH model"/></p>

<p align="center"><img src="man/figures/km.png" width="70%" alt="Kaplan-Meier curves by sex with confidence bands and marked times"/></p>

<p align="center"><img src="man/figures/compare.png" width="75%" alt="Cross-validated Brier score of seven models at two time horizons"/></p>

## Comparison with other packages

### What each package offers

A tick is a call that was run on a small data set; an empty cell means that no public function for the task was found in the named version. The packages have
other strengths that are not tasks of this table, and the last rows name what SurvX does not do.

**R packages.** The column riskRegression includes prodlim; the Fine-Gray model of survival is `finegray()` followed by `coxph()`, that of mstate `crprep()`.

<!-- table: features R -->
| Task | **SurvX** | survival | cmprsk | riskRegression | mets | mstate | flexsurv | dcurves |
| --- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Cumulative incidence (Aalen-Johansen) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |  |  |
| &nbsp;&nbsp;with delayed entry | ✓ | ✓ |  | ✓ | ✓ | ✓ |  |  |
| Gray's test | ✓ |  | ✓ |  |  |  |  |  |
| Incidence from cause-specific Cox models | ✓ | ✓ |  | ✓ |  | ✓ |  |  |
| Fine-Gray regression | ✓ | ✓ | ✓ | ✓ | ✓ |  |  |  |
| &nbsp;&nbsp;with delayed entry | ✓ | ✓ |  |  | ✓ | ✓ |  |  |
| &nbsp;&nbsp;with strata and clusters | ✓ | ✓ |  |  | ✓ |  |  |  |
| Direct parametric model of the incidence | ✓ |  |  |  |  |  |  |  |
| Parametric survival regression | ✓ | ✓ |  |  |  |  | ✓ |  |
| Interval-censored times | ✓ | ✓ |  |  |  |  | ✓ |  |
| Standardised (adjusted) absolute risks | ✓ |  |  | ✓ | ✓ |  |  |  |
| Brier score and AUC with competing risks | ✓ |  |  | ✓ |  |  |  |  |
| Calibration curve with competing risks | ✓ |  |  | ✓ |  |  |  |  |
| Decision curve with competing risks | ✓ |  |  |  |  |  |  | ✓ |
| Cross-validated comparison with paired tests | ✓ |  |  | ✓ |  |  |  |  |
| Guidance on the choice of a model | ✓ |  |  |  |  |  |  |  |
| Simulation that returns the true incidences | ✓ |  |  |  |  |  |  |  |
| Time-dependent covariates in the Cox model | ✓ | ✓ |  |  |  |  |  |  |
| Penalised spline terms in the Cox model |  | ✓ |  |  |  |  |  |  |
| Multi-state models beyond competing risks |  | ✓ |  |  |  | ✓ | ✓ |  |

Versions: SurvX 1.0.2, survival 3.8.13, cmprsk 2.2.12, riskRegression 2026.3.11, mets 1.3.12, mstate 0.3.3, flexsurv 2.4.0, dcurves 0.5.1.
<!-- end of table -->

**Python packages.** General packages for survival data and for competing risks. Special packages have single tasks as well: dcurves (decision curves), zepid, causallib,
econml and pytmle (causal effects, pytmle also with competing risks), gsdesign (group-sequential designs).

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

### R: accuracy and speed

22 tasks, each against the reference implementation of the same method, on **36 real data sets that ship with the reference packages** and on resamples of them up
to n = 10,000. Both sides get the same data and settings, and only the fitting call is timed (minimum of repeated runs; Windows, AMD processor with 16 threads, R 4.6.2). A
fit agrees when the relative difference is below 1e-8 (closed form) or 1e-4 (iterative). *Times faster* is the time of the reference divided by that of SurvX: below 1 the
reference is faster. The scripts and results of this run (December 2026) accompany the journal article.

<!-- table: accuracy R -->
| Task | Reference | Data sets that agree | Largest relative difference | Times faster, median | Range | At the largest n |
| --- | --- | :-: | :-: | :-: | :-: | :-: |
| Aalen-Johansen cumulative incidence | `cmprsk::cuminc` | 9 of 9 | 1e-15 | 1.5 | 1 to 3.3 | 7 (n = 10,000) |
| Fine-Gray: coefficients and variance | `cmprsk::crr` | 9 of 9 | 1e-07 | 19 | 3.2 to 97 | 7,075 (n = 10,000) |
| Gray test statistic | `cmprsk::cuminc` | 9 of 9 | 2e-15 | 15 | 12 to 29 | 17 (n = 10,000) |
| Gompertz PH: log-likelihood | `flexsurv::flexsurvreg` | 20 of 20 | 2e-07 | 10 | 4.9 to 19 | 30 (n = 10,000) |
| Royston-Parmar (3 df): log-likelihood | `flexsurv::flexsurvspline` | 20 of 20 | 4e-06 | 36 | 31 to 72 | 53 (n = 10,000) |
| Mixture cure (Weibull): log-likelihood | `flexsurvcure::flexsurvcure` | 13 of 18 | 4e-05 | 23 | 1.7 to 98 | 61 (n = 10,000) |
| Cox, gamma frailty: coefficients | `frailtyEM::emfrail` | 4 of 4 | 4e-05 | 98 | 89 to 257 | 1,159 (n = 10,000) |
| Turnbull NPMLE: log-likelihood | `icenReg::ic_np` | 3 of 3 | 4e-15 | 0.6 | 0.54 to 0.65 | 1.1 (n = 10,000) |
| Random survival forest: out-of-bag error | `randomForestSRC::rfsrc` | reported, not judged | 2e-01 | 3.3 | 1.7 to 11 | 11 (n = 3,000) |
| Brier score and time-dependent AUC | `riskRegression::Score` | 28 of 28 | 2e-14 | 58 | 14 to 81 | 14 (n = 10,000) |
| Cause-specific Cox: predicted incidence | `riskRegression::CSC` | reported, not judged | 8e-09 | 7.5 | 7 to 8.1 | 6.5 (n = 10,000) |
| Cox, cluster-robust variance | `survival::coxph` | 4 of 4 | 3e-10 | 1.3 | 1.2 to 2 | 3 (n = 10,000) |
| Cox: coefficients, variance, log-likelihood | `survival::coxph` | 24 of 24 | 9e-09 | 1.5 | 1.1 to 2.8 | 2.3 (n = 10,000) |
| Cox: predicted survival | `survival::survfit.coxph` | 20 of 20 | 1e-08 | 3.8 | 1.6 to 8.8 | 14 (n = 10,000) |
| Harrell concordance | `survival::concordance` | 20 of 20 | 2e-16 | 4.6 | 3.5 to 7.5 | 5.5 (n = 10,000) |
| Interval-censored Weibull AFT: log-likelihood | `survival::survreg` | 3 of 3 | 2e-15 | 0.79 | 0.75 to 1.3 | 1.7 (n = 10,000) |
| Kaplan-Meier: survival | `survival::survfit` | 24 of 24 | 1e-15 | 1.1 | 0.83 to 2.1 | 2.6 (n = 10,000) |
| Log-normal AFT: log-likelihood | `survival::survreg` | 20 of 20 | 4e-15 | 1.1 | 0.67 to 2.1 | 2 (n = 10,000) |
| Log-rank statistic | `survival::survdiff` | 24 of 24 | 7e-14 | 15 | 10 to 25 | 21 (n = 10,000) |
| Nelson-Aalen cumulative hazard | `survival::survfit (ctype = 1)` | 20 of 20 | 0 | 1.2 | 0.55 to 5.5 | 6.2 (n = 10,000) |
| Restricted mean survival time and SE | `survival::survfit` | 20 of 20 | 9e-16 | 12 | 5.1 to 29 | 30 (n = 10,000) |
| Weibull AFT: log-likelihood, coefficients | `survival::survreg` | 24 of 24 | 2e-09 | 1.5 | 0.72 to 2.9 | 2.1 (n = 10,000) |
<!-- end of table -->

<p align="center"><img src="man/figures/speed_ratio.svg" width="90%" alt="Speed ratio of SurvX against the reference package for 22 tasks"/></p>

<p align="center"><img src="man/figures/accuracy.svg" width="90%" alt="Largest relative difference to the reference package for 22 tasks"/></p>

For the mixture cure model SurvX reaches a *higher* log-likelihood than `flexsurvcure` on four data sets (by 2, 8, 29 and 43 units: its optimiser stops early; restarted
from its own estimates with another optimiser it climbs to the value of SurvX), and `flexsurvcure` fails on one (singular Hessian). These four are the point 4e-2 in the figure; on the data sets that agree it is 4e-5. Random survival forests draw different trees,
so their out-of-bag errors are reported and not judged.

**The Fine-Gray model against every separate implementation in R:**

<!-- table: Fine-Gray -->
| Seconds for one fit, three covariates | n = 300 | n = 1,000 | n = 3,000 | n = 10,000 | n = 30,000 | n = 100,000 |
| --- | :-: | :-: | :-: | :-: | :-: | :-: |
| `SurvX::fg` | 0.0014 | 0.0018 | 0.0028 | 0.0061 | 0.016 | 0.057 |
| `cmprsk::crr` | 0.013 | 0.22 | 4.7 | 160 | not run | not run |
| `mets::cifregFG` | 0.011 | 0.015 | 0.032 | 0.088 | 0.25 | 1.1 |
| `survival::finegray + coxph` | 0.012 | 0.1 | 1.3 | not run | not run | not run |
| `fastcmprsk::fastCrr (no variance)` | 0.0029 | 0.0058 | 0.014 | 0.046 | 0.13 | 0.43 |
<!-- end of table -->

<p align="center"><img src="man/figures/scaling.svg" width="90%" alt="Time against the sample size for six tasks, SurvX and the reference package"/></p>

**Where SurvX is not faster.** For a few hundred subjects Kaplan-Meier, Nelson-Aalen and the parametric models of `survival` take about as long, one to two milliseconds,
and the interval-censored Weibull model and the Turnbull estimator longer: the result object with its record of settings costs a fraction of a millisecond per fit, whatever n. `icenReg::ic_np()` with a matrix as input is faster up to a few thousand subjects (rows of the Turnbull estimator: SurvX 1.1.0, the others: 1.0.2).

### Python: accuracy and speed

The Python functions against the published packages with the same method. The difference is the largest absolute one over all sizes and quantities (estimates, standard errors, statistics);
the times are for the largest data set of the comparison.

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

## What is only in SurvX

To our knowledge, and from the packages compared here (please tell us if we missed one):

- **Direct parametric regression of the cumulative incidence** (Jeong and Fine 2006, 2007; the weighted and constrained estimators and the extensions
  in [Methods original to SurvX](#methods-original-to-survx)). The related direct models of `timereg::comp.risk` and `mets::binreg` use other
  baselines and estimators, so they are not an oracle for the same quantity.
- **Fine-Gray regression with delayed entry, weights, strata, clusters and offsets together, with an analytic variance** (the infinitesimal jackknife of
  Zhang, Zhang and Fine 2011 and Bellach et al. 2020, extended to weights, strata and clusters). `survival::finegray` and `mets::cifreg` cover parts of this.
- **`time_effects()`**: screening for time-varying effects with Holm adjustment, choice among forms (log, step, spline) and a bootstrap that repeats the whole selection.
- **`model_scan()` and `compare_models()`**: one call fits every suitable model for the data and ranks them by cross-validated prediction, with paired tests; the same call for
  one event type, competing risks and clustered data.
- **A single package for design, analysis and simulation**: the simulator returns the true curves, so every method in the package can be evaluated against known truth.

## Vignettes and notebooks

Each starts from a question and has the interpretation, the limitations and the references. In R they are vignettes, `vignette("group-effect", "SurvX")`; in Python the same documents, with
code and results of Python, are Jupyter notebooks that are part of the package: `survx.guide()` lists them, `survx.guide("group-effect")` opens one, and
`survx.guide("group-effect", folder="survx-guides")` copies it with its data, to be run and changed. They can also be read
[here on GitHub](../python/src/survx/guides).

| Name | Question | Python |
| --- | --- | --- |
| `overview` | 0. What does SurvX do, and why? | [notebook](../python/src/survx/guides/overview.ipynb) |
| `group-effect` | 1. Does a group or treatment change survival? | [notebook](../python/src/survx/guides/group-effect.ipynb) |
| `absolute-risk` | 2. Absolute risk when events compete | [notebook](../python/src/survx/guides/absolute-risk.ipynb) |
| `directcif` | 3. A parametric model of the incidence of every cause | [notebook](../python/src/survx/guides/directcif.ipynb) |
| `adjusted-effect` | 4. The adjusted effect of a treatment | [notebook](../python/src/survx/guides/adjusted-effect.ipynb) |
| `prediction` | 5. How good is the prediction for a new patient? | [notebook](../python/src/survx/guides/prediction.ipynb) |
| `marker-accuracy` | 6. How accurate is a marker? | [notebook](../python/src/survx/guides/marker-accuracy.ipynb) |
| `incomplete-data` | 7. Incomplete data: delayed entry, intervals, clusters | [notebook](../python/src/survx/guides/incomplete-data.ipynb) |
| `beyond-follow-up` | 8. Beyond the follow-up: parametric and cure models | [notebook](../python/src/survx/guides/beyond-follow-up.ipynb) |
| `many-covariates` | 9. Many covariates and non-linear effects | [notebook](../python/src/survx/guides/many-covariates.ipynb) |
| `trial-design` | 10. Designing a trial | [notebook](../python/src/survx/guides/trial-design.ipynb) |
| `known-truth` | 11. Data with known truth | [notebook](../python/src/survx/guides/known-truth.ipynb) |
| `simulation-studies` | 12. Evaluating a method by simulation | [notebook](../python/src/survx/guides/simulation-studies.ipynb) |
| `model-choice` | 13. Which model should I use, and what does each variable add? | [notebook](../python/src/survx/guides/model-choice.ipynb) |
| `changing-effect` | 14. When an effect changes over time | [notebook](../python/src/survx/guides/changing-effect.ipynb) |
| `monitoring` | 15. Monitoring a trial and changing it on the way | [notebook](../python/src/survx/guides/monitoring.ipynb) |
| `other-packages` | 16. Coming from survival, cmprsk or riskRegression (Python: from lifelines, scikit-survival or R) | [notebook](../python/src/survx/guides/other-packages.ipynb) |
| `validation` | 17. Validation (Python: 18) | [notebook](../python/src/survx/guides/validation.ipynb) |
| `scikit-learn` | 17. Survival models in scikit-learn pipelines (Python only) | [notebook](../python/src/survx/guides/scikit-learn.ipynb) |

## The direct models

For cause *k* and covariates *z*, the direct model specifies the cumulative incidence function itself:

$$F_k(t; z) = 1 - \{1 + \alpha_k\, e^{z^\top \beta_k}\, u_k(t)\}^{-1/\alpha_k}$$

*u<sub>k</sub>* is an increasing baseline function and α<sub>k</sub> is the link parameter of the
generalized odds rate family (Dabrowska and Doksum 1988; Jeong and Fine 2007).

| `link` | α | Effect of a covariate (`exp(beta)`) |
| --- | --- | --- |
| `"PH"` | α → 0 | subdistribution hazard ratio, as in the Fine-Gray model |
| `"PO"` | α = 1 | odds ratio of the cumulative incidence, F/(1 − F) |
| `"GOR"` | estimated | effect on the generalized odds rate scale |
| a number | fixed at that value | as for `"GOR"` |

### Baselines

| `baseline` | Baseline | Parameters (estimation scale) | Source |
| --- | --- | --- | --- |
| `"gompertz"` | *u*(t) = τ(e<sup>ρt</sup> − 1)/ρ; improper (plateau) when ρ < 0 | `rho`, `log_tau` | Jeong & Fine (2006, 2007) |
| `"gompertz3"` | three-parameter Gompertz | `rho`, `log_tau`, `zeta` | Haile et al. (2016) |
| `"weibull"` | *u*(t) = (λt)<sup>κ</sup>; no plateau | `log_lambda`, `log_kappa` | Weibull cumulative hazard (standard) |
| `"mix_weibull"` | baseline CIF p·G(t), G Weibull | `logit_p`, `log_lambda`, `log_kappa` | Larson & Dinse (1985) mixture form; see [original methods](#methods-original-to-survx) |
| `"mix_loglogistic"` | baseline CIF p·G(t), G log-logistic | `logit_p`, `log_lambda`, `log_kappa` | as above |
| `"mix_lognormal"` | baseline CIF p·G(t), G log-normal | `logit_p`, `mu`, `log_sigma` | as above |
| `"logistic3"` | modified three-parameter logistic baseline CIF | `log_b`, `c`, `logit_p` | Cheng (2009) |
| `"spline"` | log *u*(t) a restricted cubic spline in log t with `df` degrees of freedom | `gamma0`, `gamma1`, ... | Royston & Parmar (2002); Lambert et al. (2017); Mozumder et al. (2018) |

`baseline` and `link` take one value for all causes or one value per cause, for example
`baseline = c("gompertz", "weibull")`.

### Estimators

| `estimation` | What is fitted | When to use it |
| --- | --- | --- |
| `"joint"` (default) | all causes together by the full likelihood | some subjects never fail, so the CIFs level off below a total of one |
| `"weighted"` | the cause of interest (`cause =`) alone. Competing events enter through Kaplan-Meier censoring weights, as in Fine & Gray (1999). Sandwich standard errors | no model for the other causes is needed; robust when the joint model is misspecified |
| `"constrained"` | all causes, with long-run risks adding up to one: F<sub>k</sub>(t; z) = {1 − F<sub>1</sub>(∞; z)} π<sub>k</sub>(z) G<sub>k</sub>(t). G<sub>k</sub> is chosen by `cond`: `"weibull"` (default), `"logistic"`, `"loglogistic"` or `"lognormal"`; `timing = ~ age` makes it an accelerated failure time model (time ratios), `shape =` lets its shape depend on covariates | every subject eventually fails from one of the causes |

References for the estimators:
- joint: Jeong & Fine (2006, 2007)
- weighted: Fine & Gray (1999), Geskus (2011), Lambert et al. (2017)
- constrained: Shi, Cheng & Jeong (2013)

```r
fj <- directcif(Event(time, status) ~ sex + age + hgb + mspike, d)                       # joint, PH
fp <- update(fj, link = "PO")                                                              # joint, PO
fw <- directcif(Event(time, status) ~ sex + age + hgb + mspike, d, estimation = "weighted", cause = 1)
fk <- directcif(Event(time, status) ~ sex + age + hgb + mspike, d, estimation = "constrained",
                cause = 1, cond = "weibull")
fa <- update(fk, timing = ~ age)  # older patients: competing events come sooner (time ratio)
AIC(fj, fp)                       # joint and constrained fits have a full likelihood
```

**Sum of the CIFs.** The published joint model does not force the fitted CIFs of all causes to add
up to at most one.

- **Default.** SurvX fits the model as published and reports how many subjects have a fitted sum above one, both within follow-up and in the long run.
- **When the sum exceeds one.** The printed report then suggests the weighted or constrained estimator.
- **Optional constraint.** `constraint = TRUE` keeps the sum below one within follow-up.

**Convergence.** A fit counts as converged only at a stationary point where the information matrix
is positive definite. Families with a plateau are not identified when the data show no plateau.
Such fits are flagged in the output, and their standard errors are not reported.

## Interpreting the output

Printed reports are written for clinical readers:

- effects on their natural scale, with confidence intervals and p-values
- factor levels named against their reference level
- for direct models, the long-run risk at typical covariate values (mean of numeric, most frequent level of categorical covariates)
- a plain-language note on how to read each kind of effect

This is real output on the `mgus2` data:

```text
Direct parametric regression for the cumulative incidence function
  Estimation: joint likelihood of all causes (Jeong & Fine 2006, 2007)
  Subjects: 1360   censored: 397   cause 1: 114   cause 2: 849

Cause 1: baseline Gompertz, link proportional subdistribution hazards (PH)
  Effect of covariates: subdistribution hazard ratio (sHR)
                 sHR          95% CI      z       p
  sex: M vs F   0.83    0.61 to 1.14  -1.15   0.249
  age          1.011  0.992 to 1.030   1.09   0.274
  hgb          0.951  0.862 to 1.050  -0.99   0.321
  mspike        2.58    1.92 to 3.47   6.31  <0.001
  Long-run risk (plateau) at typical covariate values: 0.197 (95% CI 0.081 to 0.349)
...
NOTE: for 969 of 1360 subjects the fitted risks of all causes add up to more than 1 within follow-up
  (largest sum 1.746). The joint model assumes that some subjects never fail; consider
  estimation = "weighted" or "constrained".
```

`summary(fit)` adds:
- predicted risks with intervals at the quartiles of the event times
- baseline parameters on their natural scale
- a section on how to read the effects

| Model | `exp(coef)` | Reads as |
| --- | --- | --- |
| `cox()` | hazard ratio | effect on the rate of the event |
| `csc()` | cause-specific hazard ratio | effect on the rate of one cause among subjects still event-free. It does **not** translate directly into the cumulative incidence, which also depends on the other causes |
| `fg()`, direct `"PH"` | subdistribution hazard ratio | > 1 means a higher cumulative incidence of that cause at every time. Its size is not a ratio of risks |
| direct `"PO"` | odds ratio of the cumulative incidence | ratio of F/(1 − F) between two patients, constant over time |

For absolute risks, use `predict()` or `cif_plot()`.

## Cumulative incidence plots

`cif_plot()` draws the cumulative incidence of every cause for any model, or for a named list of
models to compare. `plot()` on a fitted model calls it, and `ggplot2::autoplot()` returns a ggplot
object.

```r
cif_plot(fj)                                                        # typical covariate values, all causes
cif_plot(fj, newdata = data.frame(sex = c("F", "M"), age = 0, hgb = 0, mspike = 1),
         labels = c("female", "male"))                              # chosen patients
cif_plot(fj, type = "marginal", reference = TRUE)                   # sample average vs Aalen-Johansen
cif_plot(fj, type = "unadjusted")                                   # the same model without covariates
cif_plot(list("direct PH" = fj, "Fine-Gray" = fg(Event(time, status) ~ sex + age + hgb + mspike, d),
              "cause-specific Cox" = csc(Event(time, status) ~ sex + age + hgb + mspike, d)),
         cause.names = c("progression", "death"), percent = TRUE)   # models side by side
cif_plot(fj, layout = "stacked")                                    # causes stacked, event-free on top
cif_data(fj)                                                        # the numbers behind the plot
```

<p align="center"><img src="man/figures/cif_profiles.png" width="85%" alt="Cumulative incidence of progression and death for a female and a male patient from the direct Gompertz PH model"/></p>

**Covariate values (`type`, `newdata`)**

| Option | Curves drawn |
| --- | --- |
| `type = "profile"` (default) | one patient with typical covariate values: mean of numeric, most frequent level of categorical covariates. The values are printed under the title |
| `newdata = data.frame(...)` | one curve per row of `newdata` |
| `type = "marginal"` | the average of the predicted curves over all subjects |
| `type = "unadjusted"` | the model refitted without covariates. This is still a parametric curve for direct models (Jeong & Fine 2006). For cause-specific Cox it equals the Aalen-Johansen estimate |

**Confidence bands**
- **Direct models:** delta method.
- **Aalen-Johansen:** Greenwood-type variance.
- **Fine-Gray and cause-specific Cox:** nonparametric bootstrap of subjects in the C++ core. Set the number of resamples with `B`. The draws come from R's generator, so `set.seed()` before the call reproduces the result, or pass `seed =`; `rng = "core"` with a whole-number `seed` uses the generator of the C++ core instead, which gives the same draws as the Python package.
- **Scale:** all intervals are built on the complementary log-log scale, so they stay inside [0, 1]. Percentile intervals are available with `interval = "percentile"`.

**Layouts:** one panel per cause (`"panels"`), all causes in one panel (`"overlay"`), or stacked
(`"stacked"`). In the stacked layout, a note marks the time from which the risks of all causes add
up to more than one.

**Everything can be switched off**, so a figure shows only what you want:

| Argument | Element | Default |
| --- | --- | --- |
| `conf.int` | confidence bands | `TRUE` |
| `risk.table` | numbers at risk under the axis | `TRUE` |
| `legend` | legend | `TRUE` |
| `caption` | line giving the covariate values | `TRUE` |
| `reference` | Aalen-Johansen curve of the whole sample | `FALSE` |
| `mark.times` | risk values written at chosen times | none |
| `percent` | probability axis in percent | `FALSE` |
| `grid` | horizontal grid lines | `FALSE` |
| `cex` | size of all text (ggplot2: base size 12 × `cex`) | `0.85` |

Further arguments:
- `cause`, `cause.names` and `labels`
- `col`, `lty` and `lwd`; the default colours are the colour-blind-safe Okabe-Ito palette
- `xlab`, `ylab`, `main`, `xlim` and `ylim`
- `engine = "ggplot2"`

Long titles and captions are wrapped to the width of the device.

`plot()` of a `km()` fit takes the same switches, and adds censoring marks and the median
(`median = TRUE`):

<p align="center"><img src="man/figures/km.png" width="70%" alt="Kaplan-Meier curves by sex with confidence bands and marked times"/></p>

## Comparing prediction models

```r
cm <- compare_models(Event(time, status) ~ sex + age + hgb + mspike, d, times = c(50, 100),
                     folds = 5, cause = 1)
cm                      # models ranked by Brier score at each horizon, with explanations
plot(cm, measure = "brier")
as.data.frame(cm)
```

By default `compare_models()` fits:
- five direct models: joint PH and PO, weighted PH and PO, and constrained PH
- the Fine-Gray model
- cause-specific Cox

Other models are listed in `models =`, each as `sx_model()` (a model of the package with its arguments) or as a
`function(formula, data)` for anything else with a `predict` method:

```r
compare_models(Event(time, status) ~ sex + age, d, times = 100,
               models = list(sx_model("fg"), sx_model("directcif", link = "PO"),
                             sx_model("csc", baseline = "weibull"), "my model" = function(f, d) csc(f, d)))
```

**Reported measures**, apparent and cross-validated with `folds` folds:
- **Brier score:** IPCW (Graf et al. 1999; Gerds & Schumacher 2006), with its standard error and interval
- **IPA:** index of prediction accuracy (Kattan & Gerds 2018)
- **Time-dependent AUC:** Blanche, Dartigues & Jacqmin-Gadda (2013), with its standard error and interval
- **Paired differences** of the Brier score and AUC from the best model, with standard errors and
  p-values from influence functions on the same subjects (as `riskRegression::Score`)
- **Calibration:** observed/expected ratio with its interval; ICI, E50 and E90 (Austin, Harrell &
  van Klaveren 2020); the calibration error described under [original methods](#methods-original-to-survx)

AIC is also reported for fits with a full likelihood. The concordance index is deliberately not in the table: it is not a proper
measure for risks at a time horizon (Blanche, Kattan & Gerds 2019); `cindex()` computes it on its
own. `decision_curve()` tells whether deciding by a model would do more good than harm.
`vignette("prediction", "SurvX")` explains every measure.

<p align="center"><img src="man/figures/compare.png" width="75%" alt="Cross-validated Brier score of seven models at two time horizons"/></p>

## Objects and methods

Fitted models are S7 objects: `CoxFit`, `FineGrayFit`, `CSCFit`, `ParCSCFit`, `ParSurvFit`,
`CureFit`, `DirectCIFFit`, `FrailtyFit`, `KMFit`, `AJFit`, `TurnbullFit`, `HazardFit`, `PHTest`,
`TimeEffects`, `AdjustedRisk`, `ModelScan` and `ModelComparison`; `cindex()` and
`decision_curve()` return S3 objects (`SurvXConcordance`, `DecisionCurve`) with `print` and `plot` methods. Properties are read with `@`, for example `fit@coefficients`,
`fit@converged` or `fit@diagnostics`, and listed with `S7::props(fit)`. The usual S3 generics work
as they do for `lm()` or `survival::coxph()`:

```r
print(fit); summary(fit); coef(fit); vcov(fit); confint(fit); estimates(fit)
logLik(fit); AIC(fit1, fit2); BIC(fit); nobs(fit); anova(fit1, fit2)
predict(fit, newdata, times, cause = 1, se = TRUE)
plot(fit); ggplot2::autoplot(fit)
formula(fit); terms(fit); model.matrix(fit); getCall(fit); update(fit, link = "PO")
as.data.frame(summary(km_fit, times = c(12, 24)))
```

See `?"SurvX-methods"` for the full list.

## Methods and references by function

SurvX is meant to be a reference implementation, not only a calculator: every estimate, test and
plot follows a published method, and the package tells you which. Each printed result ends with a
**Methods:** line naming the sources of what was computed, adapted to the options you chose, and
`sx_references(fit)` prints the full references so they can be cited and checked:

```r
fit <- cox(Event(time, status) ~ x, d)
fit                   # ... Methods: Cox (1972); Efron (1977); Breslow (1974). Full references: sx_references(fit).
sx_references(fit)    # full bibliographic references
sx_references("brier_score")
```

Where SurvX goes beyond the literature (new baselines, estimation variants), this is stated in
[Methods original to SurvX](#methods-original-to-survx).

| Function / feature | Method | References |
| --- | --- | --- |
| `km()` | product-limit estimator; Greenwood variance; log-scale intervals; median and its limits where the confidence limits of the curve cross 0.5, as in `survival::survfit` | Kaplan & Meier (1958); Greenwood (1926); Brookmeyer & Crowley (1982) |
| `rmst()` | area under the Kaplan-Meier curve up to τ | Irwin (1949); Royston & Parmar (2013) |
| `logrank_test()` | log-rank and G-rho family, stratified | Mantel (1966); Peto & Peto (1972); Harrington & Fleming (1982) |
| `aj()` | Aalen-Johansen estimator of the CIF; delta-method variance; cloglog intervals | Aalen & Johansen (1978); Kalbfleisch & Prentice (2002); Marubini & Valsecchi (1995) |
| `gray_test()` | K-sample test for CIFs; variance ported from the Fortran routine `crstm` of cmprsk | Gray (1988) |
| `cox()` | partial likelihood; Efron and Breslow ties; Breslow baseline hazard; strata; counting-process (start, stop] form; robust variance | Cox (1972); Breslow (1974); Efron (1977); Kalbfleisch & Prentice (2002); Andersen & Gill (1982); Lin & Wei (1989) |
| `csc()` | cause-specific Cox models combined into CIFs | Prentice et al. (1978); Benichou & Gail (1990) |
| `parsurv()` | parametric PH and AFT models by maximum likelihood with delayed entry; spline, piecewise exponential and generalized gamma baselines | Kalbfleisch & Prentice (2002); Lawless (2003); Klein & Moeschberger (2003); Royston & Parmar (2002); Friedman (1982); Prentice (1974); Cox et al. (2007) |
| `cure()` | mixture and non-mixture (promotion time) cure models, maximum likelihood | Boag (1949); Berkson & Gage (1952); Farewell (1982); Yakovlev & Tsodikov (1996); Chen, Ibrahim & Sinha (1999); Lambert et al. (2007) |
| `fg()` with delayed entry | censoring and truncation weights; robust variance with the weights taken as known, or bootstrap | Geskus (2011); Lin & Wei (1989); Efron & Tibshirani (1993) |
| `cox()` with `tt()`, `tt_effect()` | time-varying coefficients by splitting at the event times | Therneau & Grambsch (2000) |
| `Event(timefix = TRUE)` | times equal up to rounding error (relative to the times themselves) are tied; purpose of `survival::aeqSurv()` | Therneau, vignette "Roundoff error and tied times" of survival |
| `residuals()` | martingale, deviance, Cox-Snell, Schoenfeld and scaled Schoenfeld residuals | Cox & Snell (1968); Schoenfeld (1982); Therneau, Grambsch & Fleming (1990) |
| `ph_test()` | score test of proportional hazards with a time function g(t), exact form of `survival::cox.zph` | Grambsch & Therneau (1994); Therneau & Grambsch (2000) |
| `sx_references()` | full references of the methods behind any result | — |
| `dist_plot()` | linearising (probability) plots of the Nelson-Aalen estimate; Cox-Snell residual plot | Klein & Moeschberger (2003), Ch. 12; Collett (2015), Ch. 5 |
| `csc(baseline = )` | CIF from parametric cause-specific hazards by numerical integration | Prentice et al. (1978); Hinchliffe & Lambert (2013) |
| `hazard_np()` | Nelson-Aalen estimator; kernel-smoothed hazard with boundary kernels; cross-validated bandwidth | Nelson (1972); Aalen (1978); Ramlau-Hansen (1983); Müller & Wang (1994); Patil (1993); Hall & Marron (1991) |
| `fg()` | proportional subdistribution hazards with IPCW risk sets; robust variance; linear-time forward-backward scan | Fine & Gray (1999); Kawaguchi et al. (2021) |
| `directcif(estimation = "joint")` | direct parametric CIF models, joint likelihood | Jeong & Fine (2006, 2007) |
| links PH / PO / GOR | generalized odds rate transformation | Dabrowska & Doksum (1988); Jeong & Fine (2007) |
| `"gompertz3"`, `"logistic3"`, `"spline"` baselines | see [Baselines](#baselines) | Haile et al. (2016); Cheng (2009); Royston & Parmar (2002) |
| `directcif(estimation = "weighted")` | weighted likelihood with Kaplan-Meier censoring weights; sandwich variance | Fine & Gray (1999); Geskus (2011); Lambert, Wilkes & Crowther (2017) |
| `directcif(estimation = "constrained")` | two causes with asymptotes adding to one | Shi, Cheng & Jeong (2013); Cheng (2009) |
| `predict()` of direct models | delta method | e.g. Casella & Berger (2002), Sec. 5.5 |
| `brier_score()` | IPCW Brier score for competing risks | Graf et al. (1999); Gerds & Schumacher (2006) |
| IPA | 1 − Brier(model)/Brier(null model) | Kattan & Gerds (2018) |
| `auc_t()` | IPCW time-dependent AUC with competing risks (cases: cause of interest by t; controls: all others) | Blanche, Dartigues & Jacqmin-Gadda (2013) |
| `compare_models()` | K-fold cross-validation of the measures above; paired differences with influence-function standard errors | Hastie, Tibshirani & Friedman (2009), Sec. 7.10; Blanche, Dartigues & Jacqmin-Gadda (2013) |
| standard errors of Brier score and AUC | influence functions with the censoring weights taken as known | Blanche, Dartigues & Jacqmin-Gadda (2013); Gerds & Schumacher (2006) |
| `calibration()`: O/E, ICI, E50, E90 | Aalen-Johansen over mean predicted risk; Cox or Fine-Gray model on a natural spline of cloglog(risk) | Austin, Harrell & van Klaveren (2020) |
| `cindex()` | concordance index, IPCW weights, competing risks; infinitesimal-jackknife variance; binary indexed trees | Harrell et al. (1982); Uno et al. (2011); Wolbers et al. (2009, 2014); Therneau & Atkinson (2024) |
| C index not in the comparison tables | not proper for t-year risks | Blanche, Kattan & Gerds (2019) |
| `model_scan()`: `iauc_cv` | time-averaged AUC over the grid | Heagerty & Zheng (2005) |
| `decision_curve()` | net benefit; Kaplan-Meier / Aalen-Johansen among subjects above the threshold | Vickers & Elkin (2006); Vickers et al. (2008) |
| `anova()` | likelihood-ratio test of nested models | Wilks (1938) |
| `cif_plot()` bands for Fine-Gray / CSC | nonparametric bootstrap of subjects | Efron & Tibshirani (1993) |
| `time_effects()` | score test of proportional hazards per term with Holm adjustment; log, step (change point by profile likelihood), spline in log time and user forms compared by AIC/BIC; refit on data split at the event times; bootstrap of the whole procedure | Grambsch & Therneau (1994); Holm (1979); Hess (1994); Gray (1992); Buchholz & Sauerbrei (2011) |
| `adjusted_risk()` | g-formula (standardisation) and inverse probability of treatment weighting with stabilised weights; weighted Kaplan-Meier / Aalen-Johansen; balance by standardised mean differences | Robins (1986); Cole & Hernan (2004); Neumann & Billionnet (2016); Austin & Stuart (2015); Hernan & Robins (2020); target populations: Li, Morgan & Zaslavsky (2018); Li & Li (2019); Li & Greene (2013); Mao, Li & Greene (2019) |
| `turnbull()` | NPMLE on the innermost intervals; EM-ICM algorithm; Kuhn-Tucker check; logrank test with Finkelstein scores and permutational variance | Turnbull (1976); Peto (1973); Wellner & Zhan (1997); Groeneboom & Wellner (1992); Jongbloed (1998); Gentleman & Geyer (1994); Finkelstein (1986); Fay & Shaw (2010) |
| `parsurv()` / `directcif()` with `Interval()` | full likelihood S(L) - S(R) (F_k(R) - F_k(L) for competing risks) | Lindsey & Ryan (1998); Sun (2006); Hudgens, Satten & Longini (2001) |
| `frailty()` in `cox()`, `parsurv()` | shared gamma frailty, marginal likelihood; Breslow baseline profiled out by EM; profile likelihood variance; half chi-square test | Clayton (1978); Klein (1992); Nielsen et al. (1992); Murphy & van der Vaart (2000); Self & Liang (1987); Duchateau & Janssen (2008) |
| Optimiser | Levenberg-Marquardt with Marquardt scaling | Levenberg (1944); Marquardt (1963) |
| Plot colours | Okabe-Ito palette | Okabe & Ito (2008) |

### References

- Aalen OO (1978). Nonparametric inference for a family of counting processes. Annals of Statistics 6:701-726.
- Aalen OO, Johansen S (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. Scandinavian Journal of Statistics 5:141-150.
- Akaike H (1974). A new look at the statistical model identification. IEEE Transactions on Automatic Control 19:716-723.
- Amico M, Van Keilegom I (2018). Cure models in survival analysis. Annual Review of Statistics and Its Application 5:311-342.
- Andersen PK, Borgan O, Gill RD, Keiding N (1993). Statistical Models Based on Counting Processes. Springer, New York.
- Andersen PK, Geskus RB, de Witte T, Putter H (2012). Competing risks in epidemiology: possibilities and pitfalls. International Journal of Epidemiology 41:861-870.
- Andersen PK, Gill RD (1982). Cox's regression model for counting processes: a large sample study. Annals of Statistics 10:1100-1120.
- Austin PC, Fine JP (2017). Practical recommendations for reporting Fine-Gray model analyses for competing risk data. Statistics in Medicine 36:4391-4400.
- Austin PC, Harrell FE, van Klaveren D (2020). Graphical calibration curves and the integrated calibration index (ICI) for survival models. Statistics in Medicine 39:2714-2742.
- Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. Statistics in Medicine 34:3661-3679.
- Balan TA, Putter H (2019). frailtyEM: an R package for estimating semiparametric shared frailty models. Journal of Statistical Software 90(7):1-29.
- Benichou J, Gail MH (1990). Estimates of absolute cause-specific risk in cohort studies. Biometrics 46:813-826.
- Berkson J, Gage RP (1952). Survival curve for cancer patients following treatment. Journal of the American Statistical Association 47:501-515.
- Blanche P, Dartigues JF, Jacqmin-Gadda H (2013). Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times with competing risks. Statistics in Medicine 32:5381-5397.
- Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year predicted risks. Biostatistics 20:347-357.
- Boag JW (1949). Maximum likelihood estimates of the proportion of patients cured by cancer therapy. Journal of the Royal Statistical Society, Series B 11:15-44.
- Breslow NE (1972). Discussion of the paper by D. R. Cox. Journal of the Royal Statistical Society, Series B 34:216-217.
- Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.
- Brookmeyer R, Crowley J (1982). A confidence interval for the median survival time. Biometrics 38:29-41.
- Buchholz A, Sauerbrei W (2011). Comparison of procedures to assess non-linear and time-varying effects in multivariable models for survival data. Biometrical Journal 53:308-331.
- Burnham KP, Anderson DR (2002). Model Selection and Multimodel Inference: A Practical Information-Theoretic Approach, 2nd ed. Springer, New York.
- Casella G, Berger RL (2002). Statistical Inference, 2nd ed. Duxbury, Pacific Grove, Section 5.5 (delta method).
- Chen MH, Ibrahim JG, Sinha D (1999). A new Bayesian model for survival data with a surviving fraction. Journal of the American Statistical Association 94:909-919.
- Cheng Y (2009). Modeling cumulative incidences of dementia and dementia-free death using a novel three-parameter logistic function. International Journal of Biostatistics 5(1), Article 29.
- Clayton DG (1978). A model for association in bivariate life tables and its application in epidemiological studies of familial tendency in chronic disease incidence. Biometrika 65:141-151.
- Cole SR, Hernan MA (2004). Adjusted survival curves with inverse probability weights. Computer Methods and Programs in Biomedicine 75:45-49.
- Collett D (2015). Modelling Survival Data in Medical Research, 3rd ed. Chapman and Hall/CRC, Boca Raton.
- Cox C, Chu H, Schneider MF, Munoz A (2007). Parametric survival analysis and taxonomy of hazard functions for the generalized gamma distribution. Statistics in Medicine 26:4352-4374.
- Cox DR (1972). Regression models and life-tables. Journal of the Royal Statistical Society, Series B 34:187-220.
- Cox DR, Snell EJ (1968). A general definition of residuals. Journal of the Royal Statistical Society, Series B 30:248-275.
- Dabrowska DM, Doksum KA (1988). Estimation and testing in a two-sample generalized odds-rate model. Journal of the American Statistical Association 83:744-749.
- Duchateau L, Janssen P (2008). The Frailty Model. Springer, New York.
- Efron B (1977). The efficiency of Cox's likelihood function for censored data. Journal of the American Statistical Association 72:557-565.
- Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall, New York.
- Farewell VT (1982). The use of mixture models for the analysis of survival data with long-term survivors. Biometrics 38:1041-1046.
- Fay MP, Shaw PA (2010). Exact and asymptotic weighted logrank tests for interval censored data: the interval R package. Journal of Statistical Software 36(2):1-34.
- Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing risk. Journal of the American Statistical Association 94:496-509.
- Finkelstein DM (1986). A proportional hazards model for interval-censored failure time data. Biometrics 42:845-854.
- Friedman M (1982). Piecewise exponential models for survival data with covariates. Annals of Statistics 10:101-113.
- Gentleman R, Geyer CJ (1994). Maximum likelihood for interval censored data: consistency and computation. Biometrika 81:618-623.
- Gerds TA, Andersen PK, Kattan MW (2014). Calibration plots for risk prediction models in the presence of competing risks. Statistics in Medicine 33:3191-3203.
- Gerds TA, Schumacher M (2006). Consistent estimation of the expected Brier score in general survival models with right-censored event times. Biometrical Journal 48:1029-1040.
- Gerds TA, Schumacher M (2007). Efron-type measures of prediction error for survival analysis. Biometrics 63:1283-1287.
- Geskus RB (2011). Cause-specific cumulative incidence estimation and the Fine and Gray model under both left truncation and right censoring. Biometrics 67:39-49.
- Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999). Assessment and comparison of prognostic classification schemes for survival data. Statistics in Medicine 18:2529-2545.
- Grambsch PM, Therneau TM (1994). Proportional hazards tests and diagnostics based on weighted residuals. Biometrika 81:515-526.
- Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing risk. Annals of Statistics 16:1141-1154.
- Gray RJ (1992). Flexible methods for analyzing survival data using splines, with applications to breast cancer prognosis. Journal of the American Statistical Association 87:942-951.
- Greenwood M (1926). The natural duration of cancer. Reports on Public Health and Medical Subjects 33:1-26. HMSO, London.
- Groeneboom P, Wellner JA (1992). Information Bounds and Nonparametric Maximum Likelihood Estimation. Birkhauser, Basel.
- Haile SR, Jeong JH, Chen X, Cheng Y (2016). A 3-parameter Gompertz distribution for survival data with competing risks, with an application to breast cancer data. Journal of Applied Statistics 43:2239-2253.
- Hall P, Marron JS (1991). Local minima in cross-validation functions. Journal of the Royal Statistical Society, Series B 53:245-252.
- Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA (1982). Evaluating the yield of medical tests. JAMA 247:2543-2546.
- Harrington DP, Fleming TR (1982). A class of rank test procedures for censored survival data. Biometrika 69:553-566.
- Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed. Springer, New York, Section 7.10.
- Heagerty PJ, Zheng Y (2005). Survival model predictive accuracy and ROC curves. Biometrics 61:92-105.
- Hernan MA, Robins JM (2020). Causal Inference: What If. Chapman and Hall/CRC, Boca Raton.
- Hess KR (1994). Assessing time-by-covariate interactions in proportional hazards regression models using cubic spline functions. Statistics in Medicine 13:1045-1062.
- Hinchliffe SR, Lambert PC (2013). Flexible parametric modelling of cause-specific hazards to estimate cumulative incidence functions. BMC Medical Research Methodology 13:13.
- Holm S (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics 6:65-70.
- Hudgens MG, Satten GA, Longini IM (2001). Nonparametric maximum likelihood estimation for competing risks survival data subject to interval censoring and truncation. Biometrics 57:74-80.
- Irwin JO (1949). The standard error of an estimate of expectation of life, with special reference to expectation of tumourless life in experiments with mice. Journal of Hygiene 47:188-189.
- Jeong JH, Fine J (2006). Direct parametric inference for the cumulative incidence function. Journal of the Royal Statistical Society, Series C 55:187-200.
- Jeong JH, Fine JP (2007). Parametric regression on cumulative incidence function. Biostatistics 8:184-196.
- Jongbloed G (1998). The iterative convex minorant algorithm for nonparametric estimation. Journal of Computational and Graphical Statistics 7:310-321.
- Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed. Wiley, Hoboken.
- Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete observations. Journal of the American Statistical Association 53:457-481.
- Kattan MW, Gerds TA (2018). The index of prediction accuracy: an intuitive measure useful for evaluating risk prediction models. Diagnostic and Prognostic Research 2:7.
- Kawaguchi ES, Shen JI, Suchard MA, Li G (2021). Scalable algorithms for large competing risks data. Journal of Computational and Graphical Statistics 30:685-693.
- Klein JP (1992). Semiparametric estimation of random effects using the Cox model based on the EM algorithm. Biometrics 48:795-806.
- Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer, New York.
- Lambert PC, Thompson JR, Weston CL, Dickman PW (2007). Estimating and modeling the cure fraction in population-based cancer survival analysis. Biostatistics 8:576-594.
- Lambert PC, Wilkes SR, Crowther MJ (2017). Flexible parametric modelling of the cause-specific cumulative incidence function. Statistics in Medicine 36:1429-1446.
- Larson MG, Dinse GE (1985). A mixture model for the regression analysis of competing risks data. Journal of the Royal Statistical Society, Series C 34:201-211.
- Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should report results on all cause-specific hazards and cumulative incidence functions. Journal of Clinical Epidemiology 66:648-653.
- Lawless JF (2003). Statistical Models and Methods for Lifetime Data, 2nd ed. Wiley, Hoboken.
- Levenberg K (1944). A method for the solution of certain non-linear problems in least squares. Quarterly of Applied Mathematics 2:164-168.
- Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American Statistical Association 84:1074-1078.
- Lindsey JC, Ryan LM (1998). Tutorial in biostatistics: methods for interval-censored data. Statistics in Medicine 17:219-238.
- Maller RA, Zhou X (1996). Survival Analysis with Long-Term Survivors. Wiley, Chichester.
- Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. Cancer Chemotherapy Reports 50:163-170.
- Marquardt DW (1963). An algorithm for least-squares estimation of nonlinear parameters. Journal of the Society for Industrial and Applied Mathematics 11:431-441.
- Marubini E, Valsecchi MG (1995). Analysing Survival Data from Clinical Trials and Observational Studies. Wiley, Chichester.
- Mozumder, S. I., Rutherford, M. J. and Lambert, P. C. (2018). Direct likelihood inference on the cause-specific cumulative incidence function: a flexible parametric regression modelling approach. *Statistics in Medicine*, 37(1), 82–97. doi:10.1002/sim.7498
- Mueller HG, Wang JL (1994). Hazard rate estimation under random censoring with varying kernels and bandwidths. Biometrics 50:61-76.
- Murphy SA, van der Vaart AW (2000). On profile likelihood. Journal of the American Statistical Association 95:449-465.
- Nelson W (1972). Theory and applications of hazard plotting for censored failure data. Technometrics 14:945-966.
- Neumann A, Billionnet C (2016). Covariate adjustment of cumulative incidence functions for competing risks data using inverse probability of treatment weighting. Computer Methods and Programs in Biomedicine 129:63-70.
- Nielsen GG, Gill RD, Andersen PK, Sorensen TIA (1992). A counting process approach to maximum likelihood estimation in frailty models. Scandinavian Journal of Statistics 19:25-43.
- Okabe M, Ito K (2008). Color universal design (CUD): how to make figures and presentations that are friendly to colorblind people. https://jfly.uni-koeln.de/color/
- Ozenne BMH, Scheike TH, Staerk L, Gerds TA (2020). On the estimation of average treatment effects with right-censored time to event outcome and competing risks. Biometrical Journal 62:751-763.
- Patil PN (1993). On the least squares cross-validation bandwidth in hazard rate estimation. Annals of Statistics 21:1792-1810.
- Peto R (1973). Experimental survival curves for interval-censored data. Applied Statistics 22:86-91.
- Peto R, Peto J (1972). Asymptotically efficient rank invariant test procedures. Journal of the Royal Statistical Society, Series A 135:185-207.
- Prentice RL (1974). A log gamma model and its maximum likelihood estimation. Biometrika 61:539-544.
- Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978). The analysis of failure times in the presence of competing risks. Biometrics 34:541-554.
- Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state models. Statistics in Medicine 26:2389-2430.
- Ramlau-Hansen H (1983). Smoothing counting process intensities by means of kernel functions. Annals of Statistics 11:453-466.
- Robins J (1986). A new approach to causal inference in mortality studies with a sustained exposure period: application to control of the healthy worker survivor effect. Mathematical Modelling 7:1393-1512.
- Royston P, Parmar MKB (2002). Flexible parametric proportional-hazards and proportional-odds models for censored survival data, with application to prognostic modelling and estimation of treatment effects. Statistics in Medicine 21:2175-2197.
- Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. BMC Medical Research Methodology 13:152.
- Schoenfeld D (1982). Partial residuals for the proportional hazards regression model. Biometrika 69:239-241.
- Schwarz G (1978). Estimating the dimension of a model. Annals of Statistics 6:461-464.
- Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. Journal of the American Statistical Association 82:605-610.
- Shi H, Cheng Y, Jeong JH (2013). Constrained parametric model for simultaneous inference of two cumulative incidence functions. Biometrical Journal 55:82-96.
- Stone M (1974). Cross-validatory choice and assessment of statistical predictions. Journal of the Royal Statistical Society, Series B 36:111-147.
- Sun J (2006). The Statistical Analysis of Interval-censored Failure Time Data. Springer, New York.
- Therneau T, Atkinson E (2024). Concordance. Vignette of the R package survival.
- Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer, New York.
- Therneau TM, Grambsch PM, Fleming TR (1990). Martingale-based residuals for survival models. Biometrika 77:147-160.
- Therneau TM. Roundoff error and tied times. Vignette of the R package survival.
- Turnbull BW (1976). The empirical distribution function with arbitrarily grouped, censored and truncated data. Journal of the Royal Statistical Society, Series B 38:290-295.
- Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ (2011). On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Statistics in Medicine 30:1105-1117.
- Vickers AJ, Cronin AM, Elkin EB, Gonen M (2008). Extensions to decision curve analysis, a novel method for evaluating diagnostic tests, prediction models and molecular markers. BMC Medical Informatics and Decision Making 8:53.
- Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel method for evaluating prediction models. Medical Decision Making 26:565-574.
- Wald A (1943). Tests of statistical hypotheses concerning several parameters when the number of observations is large. Transactions of the American Mathematical Society 54:426-482.
- Wellner JA, Zhan Y (1997). A hybrid algorithm for computation of the nonparametric maximum likelihood estimator from censored data. Journal of the American Statistical Association 92:945-959.
- White H (1982). Maximum likelihood estimation of misspecified models. Econometrica 50:1-25.
- Wilks SS (1938). The large-sample distribution of the likelihood ratio for testing composite hypotheses. Annals of Mathematical Statistics 9:60-62.
- Wolbers M, Blanche P, Koller MT, Witteman JCM, Gerds TA (2014). Concordance for prognostic models with competing risks. Biostatistics 15:526-539.
- Wolbers M, Koller MT, Witteman JCM, Steyerberg EW (2009). Prognostic models with competing risks: methods and application to coronary risk prediction. Epidemiology 20:555-561.
- Yakovlev AY, Tsodikov AD (1996). Stochastic Models of Tumor Latency and Their Biostatistical Applications. World Scientific, Singapore.

## Methods original to SurvX

The following elements are not taken from the literature cited above. They were designed for this
package and are documented in the help pages:

- **Mixture baselines.** The baselines `mix_weibull`, `mix_loglogistic` and `mix_lognormal` combine a mixture baseline CIF p·G(t) with the direct-model links. The mixture idea itself goes back to Larson and Dinse (1985).
- **Families for G.** The constrained model offers Weibull, log-logistic and log-normal families for G, in addition to the modified logistic form used by Shi, Cheng and Jeong (2013).
- **Constrained model with K causes and covariates of G<sub>k</sub>.** The extension of the constrained model to any number of causes (multinomial shares) and the accelerated failure time model with optional shape regression for the time distributions G<sub>k</sub>, which keeps the long-run incidences adding up to one for every covariate value.
- **Weighted likelihood.** The weighted estimator uses a time-integrated form of the weighted likelihood. The `censoring_grid` option coarsens the censoring distribution to speed up large fits.
- **Optimiser.** The fits use a staged strategy (baseline first, then all parameters), detection of stalled or diverging fits, and a rescaled spline basis.
- **Calibration error.** This is the mean absolute difference between predicted risk and Aalen-Johansen risk within groups of predicted risk.
- **Bootstrap bands.** The bootstrap bands for Fine-Gray and cause-specific Cox curves use the bootstrap standard error on the complementary log-log scale.
- **Choosing time-varying forms.** `time_effects()` combines published pieces (score test, Holm adjustment, AIC/BIC among candidate forms, change point by profile likelihood) into one procedure, and its bootstrap repeats the whole selection.
- **Direct CIF models with interval censoring.** The direct parametric models of Jeong and Fine are fitted to interval-censored competing risks data with the likelihood of Hudgens, Satten and Longini (2001).
- **Identified range of the Turnbull curve.** Next to the usual linear interpolation inside the innermost intervals, the survival table gives the range of values that the data do not distinguish.
- **Frailty variance.** For the Breslow baseline, the Hessian of the profile likelihood is obtained by central differences of its exact gradient.

These choices still need independent assessment. Please cite the package when you use them.

## Related software

- [survival](https://CRAN.R-project.org/package=survival): Kaplan-Meier, Cox and multi-state models
- [cmprsk](https://CRAN.R-project.org/package=cmprsk): cumulative incidence, Gray's test and the Fine-Gray model
- [riskRegression](https://CRAN.R-project.org/package=riskRegression): absolute risk regression and prediction performance
- [flexsurv](https://CRAN.R-project.org/package=flexsurv): flexible parametric survival and multi-state models
- [timeROC](https://CRAN.R-project.org/package=timeROC): time-dependent ROC curves
- [icenReg](https://CRAN.R-project.org/package=icenReg) and [interval](https://CRAN.R-project.org/package=interval): interval-censored data
- [frailtyEM](https://CRAN.R-project.org/package=frailtyEM), [parfm](https://CRAN.R-project.org/package=parfm) and [frailtypack](https://CRAN.R-project.org/package=frailtypack): frailty models

## R and Python side by side

Both packages call the same C++ library. What differs is the language:

| | R | Python |
| --- | --- | --- |
| A model | `fg(Event(time, status) ~ age + strata(center), d)` | `survx.fg("Event(time, status) ~ age + strata(center)", d)` |
| Results | `summary(fit)`, `coef(fit)`, `confint(fit)` | `fit.summary()`, `fit.coef()`, `fit.confint()` |
| Report | `fit` | `print(fit)` |
| Data frame of a result | `as.data.frame(fit)` | `fit.to_frame()` (pandas) |
| Prediction | `predict(fit, newdata, times = 5)` | `fit.predict(newdata, times=5)` |
| Figure | `plot(fit)`, `autoplot(fit)` (ggplot2) | `fit.plot()` (matplotlib), `.save("figure.pdf")` |
| Names with a dot | `conf.int`, `p.value` | `conf_int`, `p_value` |
| Random numbers | `seed = 1`, or the generator of the session | `rng=1` or a `numpy.random.Generator`; required |
| The same random numbers in both | `rng = "core", seed = 1` | `rng=1` |
| Machine learning pipelines | | `survx.sklearn`: estimators and scorers for `Pipeline`, `cross_val_score()` and `GridSearchCV` |

More about the Python package: [python/README.md](../python/README.md).

## Limits

- Random forests are not the same computation as `randomForestSRC` (different random trees), so only the error is compared, not identical numbers.
  Use `rng = "core"` with a whole-number `seed` for results that are the same in R and Python.
- A fit is refused, with a message, when covariates are collinear; no coefficient is dropped silently.
- The comparison with the reference packages uses the settings of the task scripts on one machine and one operating
  system; the times of other machines differ, the ratios should not differ much.
- The methods named in [Methods original to SurvX](#methods-original-to-survx) still need independent assessment.

## Citation

```r
citation("SurvX")
```

Ezzatabadipour, H. (2026). *SurvX: Survival Analysis, Competing Risks, Prediction and Trial Design*. R package version 1.3.0, Python package version 1.3.0.
<https://doi.org/10.5281/zenodo.24255827>

When you use the direct models, please also cite Jeong and Fine (2006, 2007). For the weighted and constrained estimators, also cite the
references given above. Please report problems at <https://github.com/stats9/SurvX/issues>.

## License

GPL (>= 3). The variance computation of Gray's K-sample test (`src/survcore/tests.hpp`) is a port of the Fortran routine `crstm` of the cmprsk package,
(c) 2000 Robert Gray, GPL (>= 2). The routines for arithmetic, rounding, `pretty()` and `cut()` in `src/survcore/toolkit.hpp` and
`src/survcore/formulafn.hpp` are ports of R code, (c) The R Core Team and others, GPL (>= 2). Details: `inst/COPYRIGHTS`.
