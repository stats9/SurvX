# survx (Python) NEWS

Project rules: a change of numerical results needs an explicit "numerical change" line here and in `r/NEWS.md`.
The Python package is a complete port of the R package (ADR-009) and is paused until plan step R9; entries below record what
changed in the shared core and in the Python formula layer, and what the port must still follow from R.

## R side, to follow in the port (2026-12-22)

* numerical change: `predictive_bound(split = )` meets a share that is not one over a whole number by 20 folds (nearest 5%); `term_value()` computes its Wald p-values from the lower tail.

## Core (2026-12-23)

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
