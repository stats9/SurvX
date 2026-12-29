/* survcore: stable C API. Plain arrays in, plain arrays out.
 * Return value: 0 on success, negative on invalid input.
 *   -1 null pointer / bad dimension   -2 non-finite or negative input
 *   -3 no events of the requested type */
#pragma once
#include "survcore/fp_contract.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double loglik_init, loglik, grad_maxabs;
  int iterations, converged, flags, n_events;
} sc_fit_info;

/* outputs must have room for n entries; *m receives the number used. */
int sc_kaplan_meier(int n, const double* time, const int* status, const double* weights,
                    double* out_time, double* out_nrisk, double* out_nevent,
                    double* out_surv, double* out_se, int* m);
/* Nelson-Aalen cumulative hazard and its standard error at the distinct event times. */
int sc_nelson_aalen(int n, const double* time, const int* status, const double* weights,
                    double* out_time, double* out_cumhaz, double* out_se, int* m);
/* Restricted mean survival time on [0, tau]. */
int sc_rmst(int n, const double* time, const int* status, double tau, double* mean, double* se);
/* out_cif and out_se (may be null): n x K row-major. */
int sc_aalen_johansen(int n, const double* time, const int* cause, int K,
                      double* out_time, double* out_surv, double* out_cif, double* out_se, int* m);
/* Aalen-Johansen with delayed entry (entry null: none; entry < time, else -6) and the variance form: 0 Greenwood (as survfit),
   1 Aalen (the default of mstate), 2 infinitesimal jackknife (as survfit; the same as 0 without entry). Same outputs as sc_aalen_johansen. */
int sc_aalen_johansen_ext(int n, const double* entry, const double* time, const int* cause, int K, int variance_type,
                          double* out_time, double* out_surv, double* out_cif, double* out_se, int* m);
/* Restricted mean time lost to cause cause_k (1..K): integral of its Aalen-Johansen cumulative incidence over [0, tau[i]] and the
   standard error, for nt horizons (rmtl.hpp). entry null: none (entry < time, else -6). variance_type as sc_aalen_johansen_ext.
   cov (null allowed): nt x nt row-major covariance of the areas at the horizons (the diagonal is se^2). */
int sc_rmtl(int n, const double* entry, const double* time, const int* cause, int K, int cause_k, int variance_type, int nt,
            const double* tau, double* mean, double* se, double* cov);
/* Quadratic form est' cov^-1 est by Cholesky and its upper chi-square probability with p degrees of freedom (Wald test of a
   vector). Returns -4 when cov is not positive definite (never repaired). */
/* Simulated distribution of max |Z_i|, Z ~ N(0, corr) (corr p x p row-major, unit diagonal, positive semi-definite; else -4): crit is the
   level quantile of the maximum (simultaneous critical value), p_value = (1 + #{max >= observed}) / (B + 1) (NaN when observed is NaN).
   B >= 100. corr may be positive semi-definite (a fine grid of horizons); -4 when it is not a correlation matrix. The draws come from the index source, so the seed of the R generator governs them unless the core source is used. */
int sc_mvn_maxabs(int p, const double* corr, int B, unsigned long long seed, double level, double observed, double* crit, double* p_value);
int sc_wald_quadratic(int p, const double* est, const double* cov, double* stat, double* p_value);

/* ties: 0 Breslow, 1 Efron. X row-major n x p. beta: in = start (or zeros), out = estimate.
 * var: p x p inverse information, filled with NaN when it is not positive definite. */
int sc_coxph(int n, int p, const double* time, const int* status, const double* X,
             const double* weights, int ties, int max_iter, double tol,
             double* beta, double* var, sc_fit_info* info);
/* Extended Cox model: entry (null: none) gives (entry, time] intervals for delayed entry and
 * time-varying covariates (Andersen & Gill 1982); strata (null: none) are codes 0, 1, ... with a
 * separate baseline hazard per stratum. Baseline output is ordered by stratum, then time;
 * out_strata receives the stratum of every entry. sc_coxph_score gives the n x p score residuals
 * (row-major) for the robust variance of Lin & Wei (1989).
 * offset (null: 0; length n) is a known term o_i of the linear predictor, eta_i = x_i beta + o_i
 * (ADR-011); a non-finite offset returns -2. The baseline is at x = zref (null: 0) and offset 0. */
int sc_coxph_ext(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                 const double* X, const double* weights, const double* offset, int ties, int max_iter, double tol,
                 double* beta, double* var, sc_fit_info* info);
/* Cox models with effects that change with time (Therneau & Grambsch 2000, sec. 6.2, 6.5; survcore/cox_tv.hpp), without splitting the
 * follow-up: h(t | x) = h0(t) exp(o + beta'x + sum_k gamma_k x[src[k]] B_bcol[k](t)). et (length m, increasing) holds the event times,
 * B (m x nb, row-major) the functions of time there; every event of positive weight must be at one of them (-2). The parameters are beta,
 * then gamma. sc_coxph_tv_batch: many models of the same rows, from 0; model f has the terms k in start[f] .. start[f + 1] - 1. Outputs:
 * loglik[f] (NaN where the fit failed), converged[f], and, unless they are null, the coefficients and variances of all models one after the
 * other (NaN where the fit failed). The fits run on up to `threads` threads; the results do not depend on the number.
 * sc_coxph_tv_score: the score residuals of the rows, n x (p + q). sc_coxph_tv_baseline: the cumulative baseline hazard at x = 0 and
 * offset 0, by stratum, then time (room for n values). */
int sc_coxph_tv_batch(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                      const double* X, const double* weights, const double* offset, int ties, int max_iter, double tol,
                      int m, const double* et, int nb, const double* B, int nfit, const int* start, const int* src, const int* bcol,
                      int threads, double* loglik, int* converged, double* beta, double* var);
int sc_coxph_tv_score(int n, int p, const double* entry, const double* time, const int* status, const int* strata, const double* X,
                      const double* weights, const double* offset, int ties, int m, const double* et, int nb, const double* B, int q,
                      const int* src, const int* bcol, const double* beta, double* U);
int sc_coxph_tv_baseline(int n, int p, const double* entry, const double* time, const int* status, const int* strata, const double* X,
                         const double* weights, const double* offset, int ties, int m, const double* et, int nb, const double* B, int q,
                         const int* src, const int* bcol, const double* beta, double* out_time, double* out_cumhaz, int* out_strata, int* nout);
int sc_coxph_ext_baseline(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                          const double* X, const double* weights, const double* offset, int ties, const double* beta,
                          const double* zref, double* out_time, double* out_cumhaz, int* out_strata, int* m);
/* Martingale residuals (Efron or Breslow form, as survival) and, for rows with an event, the
 * risk-set covariate means of their Schoenfeld residuals (n x p row-major, NaN elsewhere). */
int sc_coxph_resid(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                   const double* X, const double* weights, const double* offset, int ties, const double* beta,
                   double* mart, double* xbar);
int sc_coxph_score(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                   const double* X, const double* weights, const double* offset, int ties, const double* beta, double* U);
int sc_coxph_eval(int n, int p, const double* time, const int* status, const double* X,
                  const double* weights, int ties, const double* beta,
                  double* loglik, double* grad, double* info_matrix);

/* cause: 0 censored, `interest` the event of interest, other values competing.
 * var_model: inverse information. var_robust: sandwich variance of Fine & Gray (1999, Sec. 4).
 * Either may be null. */
int sc_finegray(int n, int p, const double* time, const int* cause, const double* X,
                int interest, int max_iter, double tol,
                double* beta, double* var_model, double* var_robust, sc_fit_info* info);
int sc_finegray_eval(int n, int p, const double* time, const int* cause, const double* X,
                     int interest, const double* beta,
                     double* loglik, double* grad, double* info_matrix);
/* Score test of proportional subdistribution hazards (Zhou, Fine & Laird 2013) at the coefficients beta of a Fine-Gray fit;
 * per column, per term (term_of: 0..nterm-1) and global. The modifiers are those of sc_fg_fit with the same meaning (entry,
 * weights, offset, strata, cens_group, cens_model, Z_cens, Z_trunc, entry_weights, cluster, max_iter and tol of the censoring
 * models); with none of them the test is that of the source, otherwise the extension of ADR-025 (the covariance includes the
 * estimation of the weights and is summed within clusters). transform: 0 identity, 1 log, 2 rank, 3 one minus the weighted
 * Kaplan-Meier estimate of the Fine-Gray risk set. Per event of interest (*nd, time order; room for n): subject (0-based), time,
 * g and Schoenfeld-type residuals (nd x p). -2: invalid values or log of a non-positive time; -4: singular information, no
 * event or a censoring model that did not converge; -8: censoring model with entry and strata or cens_group. */
int sc_fg_psh_test(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                   const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
                   const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster,
                   int max_iter, double tol, const double* beta, int transform, const int* term_of, int nterm,
                   double* chi_col, double* p_col, double* chi_term, double* df_term, double* p_term, double* chi_glob,
                   double* p_glob, int* nd, int* rows, double* ev_time, double* g, double* resid);


/* Baseline cumulative (subdistribution) hazard at covariate value zref (null = zeros),
 * at the distinct event times. Outputs need room for n entries. */
int sc_coxph_baseline(int n, int p, const double* time, const int* status, const double* X,
                      const double* weights, int ties, const double* beta, const double* zref,
                      double* out_time, double* out_cumhaz, int* m);
int sc_finegray_baseline(int n, int p, const double* time, const int* cause, const double* X,
                         int interest, const double* beta, const double* zref,
                         double* out_time, double* out_cumhaz, int* m);
/* out: n_new x m row-major. mode 0: survival exp(-H e^lp); mode 1: CIF 1 - exp(-H e^lp). */
int sc_predict_from_cumhaz(int m, const double* cumhaz, int n_new, const double* lp, int mode, double* out);

/* Cumulative incidence from K cause-specific Cox models (causes coded 1..K).
 * betas: K x p row-major. product_limit 1: S(t) = prod(1 - sum_k dH_k); 0: exp(-sum_k H_k).
 * out_time needs n entries; m receives the number of distinct event times. times NULL (nt 0): out_cif needs
 * n_new * n * K entries, the curves at every event time, laid out [new][time][cause]. Otherwise nt times (any order,
 * finite: -2) and out_cif needs n_new * nt * K entries, the step function at those times (0 before the first event),
 * so memory does not grow with the number of events.
 * Offsets (ADR-011; each may be null, non-finite: -2): for cause k the linear predictor is x beta_k + offset_i +
 * offset_cause[k * n + i] (K x n row-major), summed here in the core; offset_new (n_new) and offset_cause_new
 * (K x n_new) are the same for the new rows. Baselines are at x = column means and offset 0.
 * Rows with the same linear predictors are computed once. */
int sc_csc_cif(int n, int p, const double* time, const int* cause, const double* X, const double* offset,
               const double* offset_cause, int K, const double* betas, int ties, int n_new, const double* Xnew,
               const double* offset_new, const double* offset_cause_new, int product_limit, int nt, const double* times,
               double* out_time, double* out_cif, int* m, int* capped);

/* K-sample tests. group codes 0..K-1; strata may be null.
 * out_score, out_var (K x K) and, for the log-rank test, out_obs / out_exp may be null. */
int sc_logrank(int n, const double* time, const int* status, const int* group, int K,
               const int* strata, double rho, double* stat, int* df, double* p_value,
               double* out_obs, double* out_exp, double* out_var);
int sc_gray_test(int n, const double* time, const int* cause, const int* group, int K,
                 const int* strata, int interest, double rho, double* stat, int* df,
                 double* p_value, double* out_score, double* out_var);
/* Area-between-curves test of equal cumulative incidence of `cause` for two groups (group codes 0 and 1), with a
 * wild bootstrap null distribution (Mack, Ditzhaus, Munko & Pauly 2026, arXiv:2601.16368). entry NULL or delayed
 * entry times (independent left truncation). Interval [t1, t2]; B bootstrap replications (0 = statistic only);
 * multiplier 0 normal, 1 Rademacher, 2 centred Poisson(1). Draws come from splitmix64(seed) or the installed index
 * source. out_boot (length B) receives the bootstrap statistics; out_range (2) the interval used (t1 or t2 NaN: the
 * default described in capi.cpp). -1 bad shape, -2 invalid values, -3 no subject under
 * observation somewhere in [t1, t2) for one group, -6 entry >= time. */
int sc_area_test(int n, const double* entry, const double* time, const int* status, const int* group, int cause,
                 double t1, double t2, int B, int multiplier, unsigned long long seed,
                 double* stat, double* p_value, double* out_boot, double* out_range);
/* Simultaneous confidence band (1 - alpha) for the cumulative incidence of `cause` (Aalen-Johansen), by multiplier resampling
 * (Lin 1997; Beyersmann, Di Termini & Pauly 2013; Dobler, Beyersmann & Pauly 2017). type 0 equal precision, 1 Hall-Wellner;
 * c_lo, c_hi: equal precision keeps the times with c_lo <= sigma^2/(1 + sigma^2) <= c_hi (0 <= c_lo < c_hi <= 1); [t1, t2] optional limits (NaN = none); B resampling draws; multiplier 0 normal, 1 Rademacher, 2 centred Poisson(1).
 * entry NULL or delayed entry times. Outputs over the distinct event times (arrays of length n): m, time, F, sigma2
 * (variance of sqrt(n)(F-hat - F) divided by (1 - F)^2), lower, upper (NaN outside the band range); q the boundary
 * value; out_range (2) first and last time of the band; out_sup (B) the suprema. -1 bad shape, -2 invalid values,
 * -3 no usable time (no event of the cause, or F not in (0, 1)), -6 entry >= time. */
int sc_aj_band(int n, const double* entry, const double* time, const int* status, int cause, int type, double alpha,
               double c_lo, double c_hi, double t1, double t2, int B, int multiplier, unsigned long long seed,
               int* m, double* out_time, double* out_F, double* out_sigma2, double* out_lower, double* out_upper,
               double* q, double* out_range, double* out_sup);
/* Band for the difference of the cumulative incidence functions of two groups (group 0 and 1) and Kolmogorov-Smirnov type test
 * (Lin 1997, two-sample problem, K = 1). cause >= 1; t1, t2 limits (NaN = default as sc_area_test); B >= 0 draws; multiplier as
 * sc_aj_band. Outputs over the event times of the cause in the range with both groups under observation (arrays of length n):
 * m, out_time, out_diff (F-hat of group 0 minus group 1), out_lower, out_upper (NaN when B = 0); stat (sup |diff|), p_value
 * (NaN when B = 0), q boundary value, out_range (2), out_sup (B). -1 bad shape, -2 invalid values, -3 no usable time, -6 entry >= time. */
int sc_aj_diff_band(int n, const double* entry, const double* time, const int* status, const int* group, int cause, double t1, double t2,
                    double alpha, int B, int multiplier, unsigned long long seed, int* m, double* out_time, double* out_diff,
                    double* out_lower, double* out_upper, double* stat, double* p_value, double* q, double* out_range, double* out_sup);
double sc_chisq_upper(double x, double df);

/* ---------------- Phase 2: direct parametric CIF models ----------------
 * cause: 0 censored, 1..K.
 * Link (Jeong & Fine 2007): alpha_free[k] = 1: alpha_k estimated (alpha_value[k] = start value);
 * alpha_free[k] = 0: alpha_k fixed at alpha_value[k] (0 = proportional hazards, 1 = proportional odds).
 * Baseline per cause (null = all Gompertz):
 *   0 Gompertz (Jeong & Fine 2006)            parameters rho, log tau
 *   1 three-parameter Gompertz (Haile et al. 2016)        rho, log tau, zeta
 *   2 Weibull                                  log lambda, log kappa
 *   3 mixture Weibull, 4 mixture log-logistic  logit p, log lambda, log kappa
 *   5 mixture log-normal                       logit p, mu, log sigma
 *   6 modified three-parameter logistic (Cheng 2009)      log b, c, logit p
 *   7 restricted cubic spline in log time (Royston & Parmar 2002; Mozumder et al. 2018)   gamma_0, gamma_1, ...
 * Spline knots: n_knots[k] knots of cause k (boundary knots first and last, in log time), all causes
 * concatenated in `knots`; n_knots[k] = 0 gives the 1-d.f. spline. n_knots / knots may be null.
 * Baselines 2-5 and 7 need strictly positive times.
 * Parameter vector theta, per cause in order: baseline parameters, [alpha_k if free], beta_k (p values).
 * constraint 0: the model as published; the sum of the fitted CIFs is only reported (default).
 * constraint 1: steps leaving { sum_k F_k(t_max; z_i) < 1 for all i } are rejected.
 * init: start values (length nparam) or null for the data-driven start.
 * diag (length 5, may be null): number of subjects with sum_k F_k(t_max) > 1, the largest such sum,
 * the same two at t = infinity, and the earliest time at which a subject's sum crosses 1 (NaN if none).
 * info->flags additionally uses 16 (sum exceeds 1 within the data range), 32 (exceeds 1 at infinity),
 * 64 (constrained fit stopped on the boundary). */
int sc_directcif_nparam(int p, int K, const int* alpha_free, const int* baseline, const int* n_knots);
/* Default knots of cause k (1..K) for a spline with df degrees of freedom: out_knots needs df + 1 entries. */
int sc_directcif_default_knots(int n, const double* time, const int* cause, int k, int df, double* out_knots, int* n_knots);
const char* sc_directcif_base_param_name(int baseline, int j);
int sc_directcif_fit(int n, int p, int K, const double* time, const int* cause, const double* X,
                     const int* alpha_free, const double* alpha_value, const int* baseline,
                     const int* n_knots, const double* knots, int constraint,
                     const double* init, int max_iter, double tol,
                     double* theta, double* var, sc_fit_info* info, double* diag);
/* Interval-censored data (survcore/directcif.hpp, DirectCIFModel::set_time2): an event of cause
 * cause_i in (time_i, time2_i]; time2_i = time_i an exact time, time_i = 0 left censoring; censored
 * subjects (cause 0) at time_i, time2 ignored. Other arguments as sc_directcif_fit. */
int sc_directcif_fit_ic(int n, int p, int K, const double* time, const double* time2, const int* cause, const double* X,
                        const int* alpha_free, const double* alpha_value, const int* baseline,
                        const int* n_knots, const double* knots, int constraint,
                        const double* init, int max_iter, double tol,
                        double* theta, double* var, sc_fit_info* info, double* diag);
int sc_directcif_eval_ic(int n, int p, int K, const double* time, const double* time2, const int* cause, const double* X,
                         const int* alpha_free, const double* alpha_value, const int* baseline,
                         const int* n_knots, const double* knots, const double* theta,
                         double* loglik, double* grad, double* info_matrix);
int sc_directcif_eval(int n, int p, int K, const double* time, const int* cause, const double* X,
                      const int* alpha_free, const double* alpha_value, const int* baseline,
                      const int* n_knots, const double* knots, const double* theta,
                      double* loglik, double* grad, double* info_matrix);
/* CIF of cause `k` (1..K) for n_new covariate rows at nt times (a time may be +infinity: the
 * plateau; 1 for baselines without a plateau). out_cif, out_se: n_new x nt row-major; out_se
 * (delta method) needs var, both may be null. */
int sc_directcif_predict(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                         const int* n_knots, const double* knots,
                         const double* theta, const double* var, int k, int n_new, const double* Xnew,
                         int nt, const double* times, double* out_cif, double* out_se);
/* All modifiers (docs/PARAM_DIRECT_SIGNATURES.md sec. 4; ADR-026, ADR-027). estimation 0 joint (full likelihood of all
 * causes), 1 weighted (the cause `interest` alone, K = 1; weighted counting-process rows, ADR-028: entry with
 * entry_weights 0 "zhang" / 1 "geskus", cens_group (0-based codes) for the censoring and entry estimates, no time2, constraint
 * 0, cens_model 1 not built yet: -8). time2 NULL or interval ends as sc_directcif_fit_ic. entry NULL: none; else the
 * joint likelihood conditional on being event-free at entry (each contribution divided by 1 - sum_k F_k(entry_i)); entry_i <
 * time_i (<= time_i for an interval-censored event). weights NULL: 1 (case weights, >= 0). offset NULL: 0; else n x K, column
 * k added to the linear predictor of cause k. V n x nv, vuse (sum_k nbase_k) x nv flags 0/1: V_iv zeta added to the flagged
 * baseline parameters (strata; time-varying effects of a spline baseline). Parameters per cause: baseline, [alpha], beta (p),
 * zeta (flagged pairs, baseline parameter by parameter, column order); sc_directcif_nparam2 counts them. cens_group,
 * cens_model, p_cens, Z_cens, p_trunc, Z_trunc, entry_weights, grid, interest: weighted only (NULL / 0 for joint). cluster NULL:
 * each subject its own cluster, else codes 0..n_cluster-1. Outputs (each may be NULL except theta): var_model inverse observed
 * information; var_robust H^-1 (sum_c U_c U_c') H^-1; var_analytic (weighted only, the infinitesimal jackknife with the
 * estimated censoring distribution recomputed; NaN for joint, and for weighted fits with entry, case weights, groups, V or grid until
 * ADR-028 item 5 is built); infl n_cluster x P = U_c H^-1 (joint), the influence terms of var_analytic (weighted);
 * cens_beta, cens_var, trunc_beta, trunc_var (weighted only, not written for joint); info, diag as sc_directcif_fit. */
int sc_directcif_nparam2(int p, int K, const int* alpha_free, const int* baseline, const int* n_knots, int nv, const int* vuse);
/* threads (1..1024) in sc_directcif_fit2 and sc_constrainedK_fit2: threads for the sums over the subjects from 2048 subjects on; the
 * results do not depend on it. */
int sc_directcif_fit2(int n, int p, int K, int estimation, int interest,
                      const double* entry, const double* time, const double* time2, const int* cause, const double* X,
                      const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                      const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                      const double* knots, int constraint,
                      const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                      const double* Z_trunc, int entry_weights, int grid,
                      const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                      double* theta, double* var_model, double* var_robust, double* var_analytic, double* infl,
                      double* cens_beta, double* cens_var, double* trunc_beta, double* trunc_var,
                      sc_fit_info* info, double* diag, int threads);
/* Tests of H0: theta[idx] = theta0 for nq distinct 0-based indices (survcore/score_test.hpp); chi-square with nq df.
 * sc_wald_subset: theta, var (P x P, model or robust variance) of the full fit. sc_directcif_score_test: the joint likelihood of
 * sc_directcif_fit2 (estimation 0; data, modifiers and spec of the full model as there), theta the restricted estimate in the
 * parameters of the full model (the tested parameters at their null values), nq < P; robust 0 model-based, 1 robust (scores
 * summed within clusters; cluster NULL: each subject its own); loglik (may be NULL) the log-likelihood at theta. -4: a matrix
 * to invert is not positive definite; -5: the likelihood is not finite at theta. */
int sc_wald_subset(int P, const double* theta, const double* var, int nq, const int* idx, const double* theta0,
                   double* stat, double* p_value);
int sc_directcif_score_test(int n, int p, int K, const double* entry, const double* time, const double* time2, const int* cause,
                            const double* X, const double* weights, const double* offset, int nv, const double* V,
                            const int* vuse, const int* alpha_free, const double* alpha_value, const int* baseline,
                            const int* n_knots, const double* knots, const double* theta, int nq, const int* idx, int robust,
                            const int* cluster, int n_cluster, double* loglik, double* stat, double* p_value);
/* Cumulative-residual check over time (score process; survcore/cum_resid.hpp, ADR-030) for the joint likelihood of sc_directcif_fit2
 * (estimation 0, no interval censoring), at the estimate theta. Grid: distinct event times, all but the largest, thinned to at most
 * max_grid >= 2 points (outputs sized max_grid and, per time, P); m returns its length. group: P codes in -1..G-1 (G may be 0; then
 * group may be NULL). multiplier 0 normal, 1 Rademacher, 2 centred Poisson; B draws (the p-values are NaN for B = 0); the first nkeep
 * realisations are written to out_sims (nkeep x max_grid... only m x P used per realisation). cluster NULL: each subject its own.
 * out_var (may be NULL): m x P variance of the standardised process (sum over clusters of the squared iid terms).
 * -3: fewer than 3 distinct event times; -4: the information is not positive definite; -5: the likelihood failed at a time. */
int sc_directcif_cumres_time(int n, int p, int K, const double* entry, const double* time, const int* cause, const double* X,
                             const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                             const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                             const double* knots, const double* theta, const int* cluster, int n_cluster, int max_grid,
                             const int* group, int G, int B, int multiplier, unsigned long long seed, int nkeep, int* m,
                             double* out_grid, double* out_obs, double* out_sd, double* out_sup, double* out_pval,
                             double* out_sup_group, double* out_pval_group, double* out_sims, double* out_var);
/* Cumulative residuals of the joint likelihood of sc_directcif_fit2 (estimation 0, exact times) over a covariate (xtype 0, column
 * xcol, 0-based), over the linear predictor of cause kcause (xtype 1) and, with omnibus 1, over time too (ADR-030). The cumulated
 * residual is N_k(t) - integral of the cause-specific hazard h_k = f_k/(1 - sum_j F_j) from entry. Without omnibus the process is
 * taken at the end of each follow-up (mt = 1, grid_t = +inf). Grids: event times of the cause (omnibus, at most max_grid_t, plus the
 * last follow-up time) and distinct covariate values (at most max_grid_z); both >= 2; outputs sized (max_grid_t + 1) and max_grid_z
 * (obs and out_var, which may be NULL: mt x mz, the sum over clusters of the squared iid terms; sims: nkeep x mt x mz; row-major). Statistic: sup |B| over the grid; p-value (1 + #)/(B + 1), NaN for B = 0.
 * -3: fewer than 3 events of the cause or distinct covariate values; -4: information not positive definite; -5: hazard undefined. */
int sc_directcif_cumres_resid(int n, int p, int K, const double* entry, const double* time, const int* cause, const double* X,
                              const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                              const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                              const double* knots, const double* theta, const int* cluster, int n_cluster, int kcause, int xtype,
                              int xcol, int omnibus, int max_grid_t, int max_grid_z, int B, int multiplier, unsigned long long seed,
                              int nkeep, int* mt_out, int* mz_out, double* out_grid_t, double* out_grid_z, double* out_obs,
                              double* out_sup, double* out_pval, double* out_sims, double* out_var);
/* The same checks for the weighted estimator (sc_directcif_fit2 with estimation 1, K = 1, ADR-030 stage 3; the model is rebuilt from
 * the arguments of the fit: entry, weights, offset, V, censoring groups, cens_model / Z_cens / p_trunc / Z_trunc as there, max_iter
 * and tol for the Cox models of the weights; theta the estimate; the weights are the exact ones, whatever grid the fit used). interest
 * is the cause of interest (cause: any codes, 0 censored). The null distribution accounts for the estimation of the weights (the
 * infinitesimal jackknife of every case weight with every estimated weight recomputed). Outputs and codes as the joint functions;
 * -5 also when the weights cannot be differentiated. */
int sc_directcif_cumres_time_w(int n, int p, int K, int interest, const double* entry, const double* time, const int* cause,
                               const double* X, const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                               const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                               const double* knots, const int* cens_group, int cens_model, int p_cens, const double* Z_cens,
                               int p_trunc, const double* Z_trunc, int entry_weights, int max_iter, double tol, const double* theta,
                               const int* cluster, int n_cluster, int max_grid, const int* group, int G, int B, int multiplier,
                               unsigned long long seed, int nkeep, int* m, double* out_grid, double* out_obs, double* out_sd,
                               double* out_sup, double* out_pval, double* out_sup_group, double* out_pval_group, double* out_sims,
                               double* out_var);
int sc_directcif_cumres_resid_w(int n, int p, int K, int interest, const double* entry, const double* time, const int* cause,
                                const double* X, const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                                const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                                const double* knots, const int* cens_group, int cens_model, int p_cens, const double* Z_cens,
                                int p_trunc, const double* Z_trunc, int entry_weights, int max_iter, double tol, const double* theta,
                                const int* cluster, int n_cluster, int xtype, int xcol, int omnibus, int max_grid_t, int max_grid_z,
                                int B, int multiplier, unsigned long long seed, int nkeep, int* mt_out, int* mz_out,
                                double* out_grid_t, double* out_grid_z, double* out_obs, double* out_sup, double* out_pval,
                                double* out_sims, double* out_var);
/* CIF of cause k (1..K) from a fit of sc_directcif_fit2: offset_new n_new x K and Vnew n_new x nv (NULL: 0). average 0: out
 * n_new x nt; 1: out nt, the mean over the rows. out_se (delta method) needs var; both outputs as sc_directcif_predict. */
int sc_directcif_predict2(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                          const int* n_knots, const double* knots, int nv, const int* vuse,
                          const double* theta, const double* var, int k, int n_new, const double* Xnew,
                          const double* offset_new, const double* Vnew, int nt, const double* times, int average,
                          double* out_cif, double* out_se);

/* Model-based restricted mean time lost of cause k, RMTL_k(tau | z) = int_0^tau F_k(t | z) dt (Conner & Trinquart 2021,
 * sec. 2; survcore/direct_rmtl.hpp), with the delta-method standard error (Jeong & Fine 2007, eq. (5.1)). Horizons taus: nt
 * finite values >= 0, any order. sc_directcif_rmtl2: fits of sc_directcif_fit2, arguments as sc_directcif_predict2;
 * sc_constrainedK_rmtl_cov: arguments as sc_constrainedK_predict_cov; sc_constrained_rmtl: the two-cause constrained model,
 * arguments as sc_constrained_predict plus average. average 0: out n_new x nt row-major; 1: out nt, the mean over the rows.
 * out_se may be NULL; it needs var. */
int sc_directcif_rmtl2(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                       const int* n_knots, const double* knots, int nv, const int* vuse,
                       const double* theta, const double* var, int k, int n_new, const double* Xnew,
                       const double* offset_new, const double* Vnew, int nt, const double* taus, int average,
                       double* out, double* out_se);
int sc_constrainedK_rmtl_cov(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                             int nw, const int* wuse, int nv, const int* vuse,
                             const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                             const double* Wnew, const double* Vnew, int nt, const double* taus, double* out,
                             double* out_se);
int sc_constrained_rmtl(int p, int alpha_free, double alpha_value, int baseline, int family,
                        const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                        int nt, const double* taus, double* out, double* out_se);

/* ---------------- Phase 2: prediction performance at horizon t ----------------
 * pred[i] = predicted risk of `interest` by time t for subject i. */
int sc_brier(int n, const double* time, const int* cause, int interest, const double* pred, double t,
             double* brier, double* brier_null, double* ipa);
int sc_auc(int n, const double* time, const int* cause, int interest, const double* pred, double t, double* auc);
/* outputs need room for `groups` entries; *m receives the number of groups used. cw: case weights (null: 1; see sc_assess); the group means
   and observed risks are weighted, out_size is the sum of the weights of the group. */
int sc_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t,
                   int groups, double* out_mean_pred, double* out_observed, double* out_size, double* error, int* m, const double* cw);

int sc_cv_folds(int n, int folds, unsigned long long seed, int* out_fold);

/* ---------------- Phase 2b: further estimators of the direct model ----------------
 * Weighted likelihood for one cause ("parametric Fine-Gray"): the direct model F(t; z) of
 * sc_directcif_* for the cause `interest` alone; subjects failing from other causes enter through
 * the Kaplan-Meier estimate of the censoring distribution (see directcif_weighted.hpp).
 * cause: 0 = censored, `interest`, any other positive value = competing event.
 * Parameters as one cause block of sc_directcif_fit (baseline, [alpha], beta).
 * grid > 0 coarsens the censoring distribution to at most `grid` support points (0 = exact).
 * var_robust: sandwich variance (one score per subject); var_model: inverse information. */
int sc_subdist_fit(int n, int p, const double* time, const int* cause, const double* X, int interest,
                   int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots, int grid,
                   const double* init, int max_iter, double tol,
                   double* theta, double* var_robust, double* var_model, sc_fit_info* info, int* n_support);
/* Sandwich variance of the weighted fit that includes the effect of estimating the censoring
 * distribution (exact influence of each subject, the Kaplan-Meier estimate recomputed):
 * var = var_model M var_model with M = sum_i (s_i + psi_i)(s_i + psi_i)'. Computed on the exact
 * censoring distribution. rc -4: outside the support. */
int sc_subdist_var_ipcw(int n, int p, const double* time, const int* cause, const double* X, int interest,
                        int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots,
                        const double* theta, const double* var_model, double* var);
int sc_subdist_eval(int n, int p, const double* time, const int* cause, const double* X, int interest,
                    int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots, int grid,
                    const double* theta, double* loglik, double* grad, double* info_matrix);

/* Constrained model for two causes, Shi, Cheng & Jeong (2013): cause 1 as in sc_directcif_* (a
 * baseline with a plateau: not Weibull, not spline), F_2(t; z) = {1 - F_1(inf; z)} G(t).
 * family (G): 0 modified logistic (log b, c), 1 Weibull, 2 log-logistic (log lambda, log kappa),
 * 3 log-normal (mu, log sigma). cause: 0, 1, 2. Parameters: cause 1 block, then the two of G. */
/* Constrained model for K >= 2 causes (extension of Shi, Cheng & Jeong 2013): cause 1 as in
 * sc_constrained_fit; F_k(t; z) = {1 - F_1(inf; z)} pi_k(z) G_k(t) for k = 2..K, with pi_k a
 * multinomial logit (cause 2 the reference) and G_k of family[k-2]. cause: 0 censored, 1..K.
 * Parameters: cause 1 block, (a_k, b_k) for k = 2..K, (gamma_k, delta_k) for k = 3..K.
 * K = 2 gives the model of sc_constrained_fit. predict: average = 1 gives the mean over the rows
 * of Xnew (out_cif and out_se of length nt). */
int sc_constrainedK_fit(int n, int p, const double* time, const int* cause, const double* X, int K,
                        int alpha_free, double alpha_value, int baseline, const int* family,
                        const double* init, int max_iter, double tol,
                        double* theta, double* var, sc_fit_info* info);
int sc_constrainedK_eval(int n, int p, const double* time, const int* cause, const double* X, int K,
                         int alpha_free, double alpha_value, int baseline, const int* family,
                         const double* theta, double* loglik, double* grad, double* info_matrix);
int sc_constrainedK_predict(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                            const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                            int nt, const double* times, double* out_cif, double* out_se);
/* 1 in at_limit[j] when the modified logistic time distribution j of a constrained fit has reached the exponential distribution, the
 * limit c -> -infinity of the family, where the likelihood has no maximum; par: (a_j, b_j) for j = 0..m-1. */
int sc_cond_limit(int m, const int* family, const double* par, int* at_limit);
/* The same with covariates for the time distributions G_k: an accelerated failure time model,
 * G_k(t | w, v) = G_k0(t exp(-eta_k' w)) with the shape of G_k0 shifted by zeta_k' v (see
 * ConstrainedKModel in directcif_constrained.hpp for the exact form per family). W: n x nw and V: n x nv,
 * row-major; wuse, vuse: (K - 1) x nw and (K - 1) x nv flags of 0/1, row k - 2 for cause k, the
 * columns used for that cause. Parameters: as above, then eta_k for k = 2..K (the flagged columns
 * in order), then zeta_k for k = 2..K. nw = nv = 0 gives sc_constrainedK_fit exactly. In
 * predict, Wnew and Vnew have n_new rows. */
int sc_constrainedK_fit_cov(int n, int p, const double* time, const int* cause, const double* X, int K,
                            int alpha_free, double alpha_value, int baseline, const int* family,
                            int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                            const double* init, int max_iter, double tol,
                            double* theta, double* var, sc_fit_info* info);
/* The constrained model with delayed entry, case weights and clusters (ADR-029). entry NULL: none (entry_i < time_i, each
 * contribution divided by 1 - sum_k F_k(entry_i | z_i)); weights NULL: 1 (>= 0, frequency weights of each log contribution);
 * cluster NULL: each subject its own cluster, else values 0..n_cluster-1. var_model: inverse weighted observed information;
 * var_robust (may be NULL): sandwich over clusters. No entry, weights or cluster gives sc_constrainedK_fit_cov exactly. */
int sc_constrainedK_fit2(int n, int p, const double* entry, const double* time, const int* cause, const double* X, int K,
                         const double* weights, int alpha_free, double alpha_value, int baseline, const int* family,
                         int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                         const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                         double* theta, double* var_model, double* var_robust, sc_fit_info* info, int threads);
int sc_constrainedK_eval_cov(int n, int p, const double* time, const int* cause, const double* X, int K,
                             int alpha_free, double alpha_value, int baseline, const int* family,
                             int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                             const double* theta, double* loglik, double* grad, double* info_matrix);
int sc_constrainedK_predict_cov(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                                int nw, const int* wuse, int nv, const int* vuse,
                                const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                                const double* Wnew, const double* Vnew,
                                int nt, const double* times, double* out_cif, double* out_se);
int sc_constrained_fit(int n, int p, const double* time, const int* cause, const double* X,
                       int alpha_free, double alpha_value, int baseline, int family,
                       const double* init, int max_iter, double tol,
                       double* theta, double* var, sc_fit_info* info);
int sc_constrained_eval(int n, int p, const double* time, const int* cause, const double* X,
                        int alpha_free, double alpha_value, int baseline, int family,
                        const double* theta, double* loglik, double* grad, double* info_matrix);
int sc_constrained_predict(int p, int alpha_free, double alpha_value, int baseline, int family,
                           const double* theta, const double* var, int k, int n_new, const double* Xnew,
                           int nt, const double* times, double* out_cif, double* out_se);

/* ---------------- curves for plotting ----------------
 * Mean over the rows of Xnew of the CIF of cause k, with the delta-method standard error of the mean
 * (gradient averaged over the rows). Arguments as in sc_directcif_predict / sc_constrained_predict;
 * outputs have nt entries. */
int sc_directcif_predict_mean(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                              const int* n_knots, const double* knots, const double* theta, const double* var, int k,
                              int n_new, const double* Xnew, int nt, const double* times, double* out_cif, double* out_se);
int sc_constrained_predict_mean(int p, int alpha_free, double alpha_value, int baseline, int family, const double* theta,
                                const double* var, int k, int n_new, const double* Xnew, int nt, const double* times,
                                double* out_cif, double* out_se);
/* Nonparametric bootstrap (Efron & Tibshirani 1993) of the predicted CIF of cause `interest` for the Fine-Gray
 * model (model 0) or cause-specific Cox models (model 1; ties 1 Efron / 0 Breslow, product_limit as in
 * sc_csc_cif). adjust = 0: models without covariates (coefficients fixed at zero). average = 1: the mean
 * over the rows of Xnew (outputs nt entries), else n_new x nt. B resamples of the subjects drawn with
 * splitmix64(seed); out_est from the full data; out_se the bootstrap standard deviation; out_lower and
 * out_upper percentile limits at `level`; *n_ok resamples that could be fitted. Returns -4 when the
 * model cannot be fitted to the full data. The four offset arguments are those of sc_csc_cif (resampled with their
 * subjects); they are only for model 1 with adjust = 1, otherwise -8 (reserved until fg supports an offset). */
int sc_cif_bootstrap(int model, int n, int p, const double* time, const int* cause, const double* X, const double* offset,
                     const double* offset_cause, int K, int interest,
                     int ties, int product_limit, int adjust, int n_new, const double* Xnew, const double* offset_new,
                     const double* offset_cause_new, int average, int nt,
                     const double* times, int B, unsigned long long seed, double level,
                     double* out_est, double* out_se, double* out_lower, double* out_upper, int* n_ok);

/* Parametric regression (survcore/parametric.hpp). dist: 0 exponential, 1 Weibull, 2 Gompertz,
 * 3 lognormal, 4 loglogistic, 6 Royston-Parmar spline (knots on the log-time scale, boundary knots
 * included), 7 piecewise exponential (knots = cut points); aft: 0 proportional hazards, 1 AFT. entry may be
 * null (no delayed entry); times must be positive and entry < time. theta: 1 + p (+1 shape)
 * parameters; init may be null. */
/* Parametric cure models: mixture (mixture = 1) or non-mixture (promotion time) with the cured
 * fraction expit(gamma'z); latency as in sc_par_fit. See survcore/cure.hpp. */
int sc_cure_fit(int n, int pl, int pc, int dist, int aft, int nk, const double* knots, int mixture,
                const double* entry, const double* time, const int* status, const double* Xl, const double* Xc,
                const double* init, int max_iter, double tol, double* theta, double* var, sc_fit_info* info);
/* Cure model with case weights (null: 1) and clusters (null: each subject its own; codes 0..n_cluster-1). Outputs other than
 * theta may be null: var_model inverse observed information, var_robust sandwich over the clusters (Lin & Wei 1989),
 * score n_cluster x P cluster scores. sc_cure_fit is this call without weights and clusters. */
int sc_cure_fit2(int n, int pl, int pc, int dist, int aft, int nk, const double* knots, int mixture,
                 const double* entry, const double* time, const int* status, const double* Xl, const double* Xc,
                 const double* weights, const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                 double* theta, double* var_model, double* var_robust, double* score, sc_fit_info* info);
int sc_cure_predict(int dist, int aft, int nk, const double* knots, int pl, int pc, int mixture, const double* theta,
                    const double* var, int n_new, const double* Xl, const double* Xc, int nt, const double* times,
                    int type, int average, double* out, double* out_se);
int sc_par_fit(int n, int p, int dist, int aft, int nk, const double* knots, const double* entry, const double* time,
               const int* status, const double* X, const double* init, int max_iter, double tol, double* theta,
               double* var, sc_fit_info* info);
/* Interval censoring (survcore/parametric.hpp, par_local_ic): type 0 right-censored at time, 1 exact
 * at time, 2 in (time, time2], 3 left-censored in (0, time2]. init may be null: the closed-form
 * start of the exact-time fit (exponential rate, coefficients 0) on the midpoints is then used. */
int sc_par_fit_ic(int n, int p, int dist, int aft, int nk, const double* knots, const double* time, const double* time2,
                  const int* type, const double* X, const double* init, int max_iter, double tol, double* theta,
                  double* var, sc_fit_info* info);
/* All modifiers of the parametric regression (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3). dist 0..7 as sc_par_fit
 * (8 generalized F, 9 gamma: -8, not built yet); rp_scale 0 log cumulative hazard (1 odds, 2 probit: -8, not built yet).
 * type 0 right-censored at time, 1 exact, 2 in (time, time2], 3 left-censored in (entry, time2]; time2 may be null when
 * no type is 2 or 3. entry null: none. weights null: 1 (case weights). offset null: 0 (added to the linear predictor).
 * bhazard must be null (relative survival: -8, not built yet). V n x nv, vuse nshape x nv 0/1: covariates of the shape
 * parameters; theta = (b0, b, shape, zeta for each flagged (shape, column), shape by shape). cluster null: one cluster
 * per subject, else codes 0..n_cluster-1. init null: closed-form start. Outputs may be null except theta:
 * var_model inverse observed information, var_robust sandwich over clusters, score n_cluster (or n) x P. */
int sc_par_fit2(int n, int p, int dist, int aft, int rp_scale, int nk, const double* knots,
                const double* entry, const double* time, const double* time2, const int* type, const double* X,
                const double* weights, const double* offset, const double* bhazard,
                int nv, const double* V, const int* vuse, const int* cluster, int n_cluster,
                const double* init, int max_iter, double tol,
                double* theta, double* var_model, double* var_robust, double* score, sc_fit_info* info);
/* Prediction and residuals from a fit of sc_par_fit2 (theta with zeta, same vuse). sc_par_predict2 types: 0 survival, 1 hazard,
 * 2 cumulative hazard, 3 quantile (times = probabilities), 4 restricted mean (times = tau), 5 mean survival time (nt = 1, times
 * not read; +inf when not finite). offset_new, Vnew null: 0. sc_par_residuals2 types as sc_par_residuals. rp_scale 1, 2 and
 * dist 8, 9: -8 (not built yet). */
int sc_par_predict2(int dist, int aft, int rp_scale, int nk, const double* knots, int p, int nv, const int* vuse,
                    const double* theta, const double* var, int n_new, const double* Xnew, const double* offset_new,
                    const double* Vnew, int nt, const double* times, int type, int average, double* out, double* out_se);
int sc_par_residuals2(int dist, int aft, int rp_scale, int nk, const double* knots, int p, int nv, const int* vuse,
                      const double* theta, int n, const double* X, const double* offset, const double* V, const double* time,
                      const double* entry, const int* status, int type, double* out);
/* Shared gamma frailty (survcore/frailty.hpp). */
int sc_par_frailty(int n, int p, int dist, int aft, int nk, const double* knots, const double* time, const int* status,
                   const double* X, const int* cluster, int C, const double* init, int max_iter, double tol,
                   double* theta, double* var, sc_fit_info* info, double* shape, double* rate);
/* Shared gamma frailty with the data modifiers of sc_par_fit2 (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3): weights null: 1 (case
 * weights; a whole-number weight counts as that many copies of the subject in its cluster); offset null: 0; V n x nv, vuse
 * nshape x nv as in sc_par_fit2. type 0 right-censored, 1 event. theta = (b0, b, shape, zeta, phi = log of the frailty
 * variance); var: inverse observed information of all of them; shape, rate (length C): posterior gamma of every cluster
 * frailty. cluster codes 0..C-1. init null: the fit of sc_par_fit2 without frailty and phi = log 0.5. Not built (-8): entry,
 * type 2 and 3 (time2 is not read), rp_scale 1 and 2, dist 8 and 9. sc_par_frailty is this call without modifiers. */
int sc_par_frailty2(int n, int p, int dist, int aft, int rp_scale, int nk, const double* knots,
                    const double* entry, const double* time, const double* time2, const int* type, const double* X,
                    const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                    const int* cluster, int C, const double* init, int max_iter, double tol,
                    double* theta, double* var, sc_fit_info* info, double* shape, double* rate);
int sc_cox_frailty(int n, int p, const double* time, const int* status, const double* X, const double* offset, const int* cluster, int C,
                   const double* init, int max_iter, double tol, double* est, double* var, sc_fit_info* info,
                   int* K_out, double* tk, double* hk, double* shape, double* rate);
/* As sc_cox_frailty_ext with a separate Breslow baseline for every stratum (strata 0..n_strata-1 of the rows; one frailty distribution): the
   baseline jumps tk (original time scale), hk and sk (their stratum) are stratum-major and in increasing time; -7: the stratum shift would merge
   distinct times. */
int sc_cox_frailty_strata(int n, int p, const double* start, const double* time, const int* status, const double* weight, const double* X,
                          const double* offset, const int* cluster, int C, const int* strata, int n_strata, const double* init, int max_iter,
                          double tol, double* est, double* var, sc_fit_info* info, int* K_out, double* tk, double* hk, int* sk, double* shape,
                          double* rate);
/* As sc_cox_frailty with counting-process rows (start, time] (start null: none; else 0 <= start < time, else -6) and row weights
   (null: all 1; an event row of weight w counts w events of its cluster, for a whole number w the same as w repeated rows): the Fine-Gray expansion (Katsahian et al. 2006). Same outputs. */
int sc_cox_frailty_ext(int n, int p, const double* start, const double* time, const int* status, const double* weight, const double* X,
                       const double* offset, const int* cluster, int C, const double* init, int max_iter, double tol, double* est,
                       double* var, sc_fit_info* info, int* K_out, double* tk, double* hk, double* shape, double* rate);
/* Fine-Gray model with shared gamma frailty from the subjects (no weighted rows): code 0 censored, k > 0 cause k; cause of interest.
   Same outputs as sc_cox_frailty; equal to sc_cox_frailty_ext on the sc_fg_expand rows but O(n + events) per step. */
int sc_fg_frailty(int n, int p, const double* time, const int* code, int cause, const double* X, const int* cluster, int C,
                  const double* init, int max_iter, double tol, double* est, double* var, sc_fit_info* info,
                  int* K_out, double* tk, double* hk, double* shape, double* rate);
/* Turnbull NPMLE of a survival function from interval-censored data (survcore/interval.hpp). */
int sc_turnbull(int n, const double* L, const double* R, const double* w, int max_iter, double tol, int* n_int,
                double* lo, double* hi, double* mass, int* a, int* b, double* info_d, int* info_i);
/* type: 0 survival, 1 hazard, 2 cumulative hazard, 3 quantile (times = probabilities), 4 restricted
 * mean (times = tau). average = 1: mean over the rows of Xnew (nt outputs), else n_new x nt row-major.
 * out_se by the delta method; null var gives NaN. */
int sc_par_predict(int dist, int aft, int nk, const double* knots, int p, const double* theta, const double* var,
                   int n_new, const double* Xnew, int nt, const double* times, int type, int average,
                   double* out, double* out_se);
/* CIF of cause k (1..K) or overall survival (k = 0) from K parametric cause-specific hazards. */
int sc_parcsc_predict(int K, const int* dist, const int* aft, const int* nk, const double* knots, int p,
                      const double* theta, const double* var, int k, int n_new, const double* Xnew, int nt,
                      const double* times, double tmax, int average, double* out, double* out_se);
/* As sc_parcsc_predict for K fits of sc_par_fit2 (ADR-026 addendum): theta of each cause with its zeta; nv columns of Vnew
 * (n_new x nv) common to the causes and vuse = K blocks of nshape_k x nv flags (null: none); offset_new K x n_new, cause by
 * cause (null: 0). Xnew n_new x p (covariates and stratum indicators). */
int sc_parcsc_predict2(int K, const int* dist, const int* aft, const int* nk, const double* knots, int p, int nv,
                       const int* vuse, const double* theta, const double* var, int k, int n_new, const double* Xnew,
                       const double* offset_new, const double* Vnew, int nt, const double* times, double tmax,
                       int average, double* out, double* out_se, int threads);
/* Kernel-smoothed hazard (survcore/hazard.hpp); bw <= 0: least-squares cross-validation. */
int sc_kernel_hazard(int m, const double* et, const double* d, const double* Y, double bw, int boundary,
                     int nx, const double* x, double* out_h, double* out_se, double* bw_used);

/* ---------------- numerical summaries shared by the front ends (capi_support.cpp) ----------------
 * Distribution functions: standard normal (pnorm, qnorm), upper tail of the chi-square, gamma
 * quantile (shape, rate). sc_quantile: sample quantiles exactly as R's quantile() of type 1 or 7,
 * NA and NaN dropped. sc_cif_interval: limits of a cumulative incidence on the
 * complementary log-log scale (NaN where F is 0 or 1). sc_step_at: right-continuous step function
 * (jump times t increasing; `before` before the first jump). Frailty: half chi-square test of no
 * frailty; size, events and posterior mean and limits of every cluster (cluster codes 0..C-1);
 * cumulative hazards from Breslow jumps (out n x nt); survival in mode 0 marginal, 1 conditional,
 * 2 for the cluster of each row. sc_na_table: Nelson-Aalen estimate, standard error and limits. */
double sc_qnorm(double p);
double sc_pnorm(double x);
double sc_pchisq_upper(double x, double df);
double sc_qgamma(double p, double shape, double rate);
int sc_quantile(int n, const double* x, int np, const double* p, int type, double* out);
int sc_cif_interval(int n, const double* F, const double* se, double zq, double* lower, double* upper);
int sc_step_at(int m, const double* t, const double* v, int ns, const double* s, double before, double* out);
int sc_frailty_lrt(double ll, double ll0, int boundary, double* stat, double* p);
/* Size, events and gamma posterior of the frailty of every cluster; weight: case weight of every row (null: all 1; finite and
   >= 0, else -2), events[c] = sum of weight * status over the rows of cluster c. */
int sc_frailty_clusters(int n, const int* status, const double* weight, const int* cluster, int C, const double* shape, const double* rate,
                        int boundary, double level, double* size, double* events, double* mean, double* lower,
                        double* upper);
int sc_breslow_cumhaz(int nb, const double* bh_time, const double* bh_hazard, int n, int p, const double* X,
                      const double* offset, const double* beta, int nt, const double* times, double* out);
int sc_frailty_survival(int n, int nt, const double* H, double theta, int mode, const double* shape, const double* rate,
                        double* out);
int sc_na_table(int m, const double* d, const double* Y, double zq, double* H, double* se, double* lower,
                double* upper);
/* Kaplan-Meier limits on the log scale (NaN where S = 0); first time at which a curve is at or
 * below p (NaN if never); events and numbers at risk at the distinct event times of cause k. */
int sc_km_limits(int m, const double* S, const double* se, double zq, double* lower, double* upper);
int sc_first_below(int m, const double* t, const double* v, double p, double* out);
int sc_event_counts(int n, const double* time, const int* status, int k, const double* entry, double* et, double* d,
                    double* Y, int* m);
/* Adjusted risks (survcore/adjust.hpp). sc_mlogit: multinomial logistic model of a (codes 0..K-1)
 * on X (n x p, with an intercept column), P n x K row-major. sc_ipw_weights: stabilised weights,
 * trimmed at the trim and 1 - trim quantiles. sc_balance: standardised mean differences of the q
 * columns of Xc ((K - 1) x q, NaN where undefined) and weight diagnostics per level.
 * sc_weighted_cif: weighted Aalen-Johansen estimate of cause k (entry may be null).
 * sc_boot_summary: standard deviation and percentile limits of every column of nb x m draws.
 * sc_resample: B samples of 0..n-1 with replacement (B x n). sc_stratified_folds: folds 1..folds
 * balanced within strata. Both seeded (splitmix64), the same in every front end. */
int sc_mlogit(int n, int p, const double* X, const int* a, int K, double* P, int* iterations, const double* cw);
int sc_ipw_weights(int n, int K, const double* P, const int* a, double trim, double* w, const double* cw);
/* Weights of a target population (survcore/balancing.hpp): target 0 all subjects (as sc_ipw_weights), 1 the subjects of group focal,
 * 2 overlap, 3 matching (trim must be 0 for 2 and 3); h: the weight of every subject in the target population (1; 1{a = focal}; the tilting function).
 * sc_balanced_cif: the weighted Aalen-Johansen estimate of cause `cause` in every group with these weights and its standard errors (infinitesimal
 * jackknife with the estimation of the treatment model; X null: probabilities treated as known). psi, se: K x nt; diff_se, lratio_se: (K-1) x nt
 * (against group 0). entry, cw, cluster (codes from 0): null allowed. -3: a group without subjects.
 * sc_group_histogram: weighted counts of x in nb equal bins of [lo, hi] per group (K x nb; the last bin is closed); values outside are not counted. */
int sc_balancing_weights(int n, int K, const double* P, const int* a, int target, int focal, double trim, double* w, double* h, const double* cw);
int sc_balanced_cif(int n, int p, int K, const double* X, const double* P, const int* arm, const double* time, const int* status, const double* entry,
                    int cause, int target, int focal, const double* w, const double* cw, const int* cluster, int nt, const double* tt, double* psi,
                    double* se, double* diff_se, double* lratio_se);
int sc_group_histogram(int n, const double* x, const int* group, int K, const double* w, double lo, double hi, int nb, double* count);
int sc_balance(int n, int q, const double* Xc, const int* a, int K, const double* w, const double* P, double* before,
               double* after, double* size, double* ess, double* max_weight, double* ps_min, double* ps_max, const double* cw);
int sc_weighted_cif(int n, const double* time, const int* status, const double* entry, const double* w, int k, int nt,
                    const double* tt, double* out);
int sc_boot_summary(int nb, int m, const double* draws, int finite_only, double level, double* sd, double* lower,
                    double* upper);
/* AIPTW estimator of the cumulative incidence of cause `cause` under treatment value a = 0..K-1 at nt times tau (each a grid time),
   with the augmentation by the censoring martingale when augment = 1 (aiptw.hpp). status 0 = censored. arm 0-based, e = P(A = A_i | Z_i).
   Fobs, Sobs, Gobs: n x ng row-major, cause-specific CIF, all-cause survival and censoring survival of the subject's own treatment
   at the grid; Fa: n x K x nt row-major, F(tau_j | a, Z_i); dLam (null allowed): n x ng increments of the censoring cumulative hazard; cw (null allowed): case weights. The grid holds the tau,
   the censoring times and the time just before each of them; the times of events need not be on it (aiptw.hpp). target 0: all subjects (p, X, P, focal, w not used); 1: the subjects
   of group focal, 2: overlap, 3: matching, with the weights w of sc_balancing_weights, P (n x K) and the design X (n x p; null: probabilities treated as known) of the
   treatment model. cluster (null allowed): codes from 0, for the standard errors. psi, se: K x nt; diff, diff_se, ratio, lratio_se: (K-1) x nt (against value 0). */
int sc_aiptw_cif(int n, int K, int nt, int ng, const double* grid, const double* tau, const double* time, const int* status,
                 int cause, const int* arm, const double* e, const double* Fobs, const double* Sobs, const double* Gobs,
                 const double* Fa, const double* dLam, int augment, int s_left, const double* cw, int p, const double* X,
                 const double* P, int target, int focal, const double* w, const int* cluster, double* psi, double* se, double* diff,
                 double* diff_se, double* ratio, double* lratio_se);
int sc_resample(unsigned long long seed, int n, int B, int* out);
int sc_stratified_folds(int n, const int* strata, int folds, unsigned long long seed, int* out);
/* Turnbull NPMLE summaries (survcore/interval_summary.hpp), from the innermost intervals and
 * masses of sc_turnbull. sc_tb_surv: P(T > t) (left = 1: P(T >= t)) with the identified bounds.
 * sc_tb_steps: the curve as a polyline (outputs 2 (2 J + 1)). sc_tb_quantile: first time the
 * curve drops to p. sc_tb_test: Finkelstein scores, permutational variance (group codes 0..G-1).
 * sc_tb_bootstrap: B x ng bootstrap curves (seeded). sc_grid_boot_limits, sc_column_limits,
 * sc_tb_median_limits: percentile limits from bootstrap curves. sc_approx_rows: rows interpolated
 * linearly at xout (as R's approx(rule = 1)). */
int sc_tb_surv(int J, const double* lo, const double* hi, const double* p, int nt, const double* t, int left, double* est,
               double* lower, double* upper);
int sc_tb_steps(int J, const double* lo, const double* hi, const double* p, double* time, double* surv, int* m);
int sc_tb_quantile(int m, const double* time, const double* surv, double p, double* out);
int sc_tb_test(int n, const double* L, const double* R, const int* g, int G, int max_iter, double tol, double* stat, int* df,
               double* p, double* size, double* U, double* sd);
int sc_tb_bootstrap(int n, const double* L, const double* R, int ng, const double* grid, int B, unsigned long long seed,
                    int max_iter, double tol, double* out);
int sc_grid_boot_limits(int ng, const double* grid, int B, const double* draws, int nt, const double* times, double level,
                        int min_n, double* lower, double* upper);
int sc_column_limits(int B, int m, const double* draws, double level, int min_n, double* lower, double* upper);
int sc_tb_median_limits(int ng, const double* grid, int B, const double* draws, double level, double* lower, double* upper);
int sc_approx_rows(int nr, int nx, const double* x, const double* Y, int nout, const double* xout, double* out);
/* Prediction measures of risks (n x nt) of cause `interest` at every time (sc_brier, sc_auc,
 * sc_calibration; NaN where undefined); trapezoidal mean of y over (0, grid]; non-parametric
 * probability of the event (1 - Kaplan-Meier) or cumulative incidence of `cause` at `at`. */
int sc_measures(int n, const double* time, const int* cause, int interest, int nt, const double* t, const double* risk,
                int groups, double* brier, double* brier_null, double* ipa, double* auc, double* calib);
int sc_integrate_grid(int m, const double* grid, const double* y, double* out);
int sc_np_curve(int n, const double* time, const int* status, int cause, int nt, const double* at, double* out);
/* Ranking of models on a cross-validated loss with the one-standard-error rule (rank 0 for models
 * without a finite loss); fold_loss M x folds. */
int sc_rank_one_se(int M, int folds, const double* loss, const double* fold_loss, int* rank, double* diff, double* se,
                   int* equivalent);
/* Score test of proportional hazards of a Cox model (Grambsch & Therneau 1994; survcore/phtest.hpp).
 * efron = 1: the risk-set moments of tied events follow Efron's partial likelihood (as survival::cox.zph for an Efron fit), 0: Breslow.
 * transform 0 identity, 1 log, 2 rank, 3 Kaplan-Meier, 4 weighted Kaplan-Meier of the event times. */
int sc_ph_test(int n, int p, const double* time, const int* status, const double* X, const double* beta, const double* vcov,
               const double* w, const double* offset, const double* entry, const int* strata, int efron, int transform, const int* term_of, int nterm,
               double* chi_col, double* p_col, double* chi_term, double* df_term, double* p_term, double* chi_glob,
               double* p_glob, int* nd, int* rows, double* ev_time, double* g, double* scaled);
/* Holm's adjustment of p-values (NaN left out), as R's p.adjust(method = "holm"). */
int sc_p_adjust_holm(int n, const double* p, double* out);
/* Time-varying effects (survcore/timeeffects.hpp). sc_te_split_size, sc_te_split: rows (start, stop]
 * cut at the sorted event times et strictly inside them (idx 0-based source rows). sc_te_basis:
 * built-in time functions, form 1 log(max(t, tmin/2)/tm), 2 t - tm, 3 steps 1{t > breaks_j},
 * 4 natural cubic spline in log(max(t, tmin/2)) (as splines::ns with knots and boundary knots on
 * the log scale); out nt x q. sc_te_effect: b[ix] combined with (1, B(t)), delta-method standard
 * error, hazard ratio, limits and p. sc_csc_cif and sc_cum_predict (mode 2): the sum of the incidences of the causes is kept at 1 or below, capped[row] = 1 (may be NULL)
 * where an increment was cut. sc_cum_predict: mode 0 survival, 1 cumulative incidence of one
 * hazard, 2 cumulative incidence of cause `cause` (0-based) from K cause-specific hazards, from
 * hazard increments dH (K x nr x m) on the event times tj. */
int sc_te_split_size(int n, const double* start, const double* stop, int m, const double* et, double* out);
int sc_te_split(int n, const double* start, const double* stop, const int* status, int m, const double* et, int cap, int* idx,
                double* s0, double* s1, int* st, int* nrow);
int sc_te_basis(int form, int nt, const double* t, double tmin, double tm, int nbreak, const double* breaks, int nknot,
                const double* knots, double bl, double br, double* out);
/* sc_te_effect: ix = (constant column, time-function columns), 0-based; ix[0] = -1 when there is no constant */
int sc_te_effect(int nt, int q, const double* B, int P, const double* b, const double* V, const int* ix, double zq, double* est,
                 double* se, double* hr, double* lower, double* upper, double* p);
int sc_cum_predict(int mode, int nr, int m, const double* tj, int K, const double* dH, int cause, int product_limit, int nt,
                   const double* times, double* out, int* capped);

/* Fine-Gray counting-process data with delayed entry (Geskus 2011): call with cap = 0 for *nrow,
   then with arrays of that length; id 0-based; rows with weight 0 are left out */
int sc_fg_expand(int n, const double* time, const int* status, const double* entry, int cause, int cap, int* id,
                 double* start, double* stop, int* st, double* w, int* nrow);
/* The same with case weights, censoring groups and the entry weight kind (ADR-012, plan R4). weights NULL = 1 (finite, >= 0:
   -2 otherwise); a row of weight 0 is removed. cens_group NULL = one group, else 0-based codes < n_group: the censoring,
   entry and all-cause distributions are estimated inside each group. entry_weights 0 "zhang" (Zhang, Zhang & Fine 2011,
   weight 1: one extra row per event time of the cause after the competing event), 1 "geskus" (as sc_fg_expand). Row weights
   already contain the case weight; with weights NULL, one group and entry_weights 1 the rows equal sc_fg_expand's. */
int sc_fg_expand_ext(int n, const double* time, const int* status, const double* entry, int cause, const double* weights,
                     const int* cens_group, int n_group, int entry_weights, const int* strata, int p_cens, const double* Z_cens,
                     int p_trunc, const double* Z_trunc, int max_iter, double tol, int cap, int* id, double* start, double* stop,
                     int* st, double* w, int* nrow);
/* p_cens >= 1 (plan R8, for time_effects()): the row weights come from a Cox model for the censoring time with covariates Z_cens
   (n x p_cens, row-major) and, with delayed entry, a Cox model in reversed time for the entry time with covariates Z_trunc
   (p_trunc >= 0), as in sc_fg_fit with cens_model 1; entry_weights is then ignored, strata (0-based model strata, NULL: none) is
   used without entry only, entry with strata or cens_group returns -8, -4 when a Cox fit does not converge. With p_cens = 0
   (p_trunc must be 0) strata, Z_cens, Z_trunc, max_iter and tol are ignored. */
/* Robust variance of the Fine-Gray model with time-varying effects whose weights come from Cox models for the censoring time (and
   entry time): the sandwich of the exact influence of every case weight, including the estimation of the two Cox models (plan R8;
   time_effects()). Covariate a at event time tj[j] is X[i, src[a]] * mult[a * m + j]; theta, Vinv: coefficients and inverse
   information (weights treated as known) of the Cox fit on the split data; cluster: 0-based codes or NULL; var P x P; infl n x P or
   NULL. entry NULL: no delayed entry. -1 when tj is not the vector of event times of the data, -4 when a Cox fit does not converge. */
int sc_fg_tv_var(int n, int p0, const double* X, const double* time, const int* status, const double* entry, int cause,
                 const double* weights, const double* offset, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc,
                 int P, const int* src, int m, const double* tj, const double* mult, const double* theta, const double* Vinv,
                 const int* cluster, int n_cluster, int max_iter, double tol, double* var, double* infl);
/* Fine-Gray model, all modifiers (ADR-012; signature frozen in R3, docs/R3_SIGNATURES.md section 4). entry NULL: no
 * delayed entry. status 0 censored, `cause` the event of interest, other positive codes competing. weights, offset: NULL
 * = 1 and 0. strata: model strata, 0-based (NULL: none). cens_group: 0-based groups of the censoring (G) and entry (H)
 * distributions (NULL: pooled). cens_model: 0 Kaplan-Meier; 1 Cox model for the censoring time (ADR-013, plan R8): covariates
 * Z_cens (n x p_cens, row-major, p_cens >= 1, finite), one Breslow baseline per cens_group, coefficients common to the groups;
 * with delayed entry the entry (truncation) law may depend on covariates too: p_trunc >= 0 covariates Z_trunc (n x p_trunc,
 * row-major; p_trunc = 0: marginal entry law, Z_trunc NULL) in a Cox model in reversed time, case weights 1 / H(Y | z)
 * (plan R8 step 2; fg_cov_entry.hpp; dense, no model strata and no cens_group yet: -8); entry_weights is then ignored;
 * without entry or with cens_model 0, p_trunc must be 0; outputs trunc_beta (p_trunc), trunc_var (p_trunc x p_trunc) and
 * trunc_weight (n values 1 / H(Y_i | z_i)) may be NULL. Outputs cens_beta (p_cens) and cens_var (p_cens x p_cens, model-based
 * inverse information) may be NULL; var_robust and var_analytic then include the estimation of the censoring model; with
 * cens_model 0, p_cens must be 0 and Z_cens NULL. entry_weights: 0 "zhang",
 * 1 "geskus" (ignored without entry). cluster: 0-based codes < n_cluster (NULL: each subject its own cluster). Each
 * variance output may be NULL: var_model inverse information; var_robust sandwich with the weights treated as known;
 * var_analytic the variance that includes the estimation of the weights; infl: n_cluster x p influence terms of
 * var_analytic. BUILT (R4, 2026-11-30) on the expanded data of sc_fg_expand_ext and the weighted Cox engine (Breslow), with
 * or without entry: var_model, var_robust, beta, info. var_analytic and infl: R6.
 * R5 (2026-12-01): with entry NULL the fit uses the forward-backward scan (finegray_scan.hpp; no expanded data; same numbers as
 * the expanded fit to round-off) and var_robust is the Fine-Gray sandwich WITH the correction for the estimation of the
 * censoring distribution of each group (summed over clusters); with entry it still treats the weights as known (until R6).
 * -1 bad shape, -2 invalid values, -3 no event of the cause. Cost grows with the number of expanded rows. */
int sc_fg_fit(int n, int p, const double* entry, const double* time, const int* status, int cause,
              const double* X, const double* weights, const double* offset, const int* strata,
              const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc,
              int entry_weights, const int* cluster, int n_cluster, int max_iter, double tol, double* beta, double* var_model,
              double* var_robust, double* var_analytic, double* infl, double* cens_beta, double* cens_var,
              double* trunc_beta, double* trunc_var, double* trunc_weight, sc_fit_info* info);
/* baseline cumulative subdistribution hazard of sc_fg_fit at x = zref (NULL: 0) and offset 0, per stratum (ordered by
 * stratum, then time; out_strata the stratum of each entry); outputs need room for n entries. BUILT (R4); cens_model 1 as in sc_fg_fit (the censoring model is re-fitted). */
int sc_fg_fit_baseline(int n, int p, const double* entry, const double* time, const int* status, int cause,
                       const double* X, const double* weights, const double* offset, const int* strata,
                       const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc,
                       int entry_weights, const double* beta, const double* zref, double* out_time, double* out_cumhaz, int* out_strata, int* m);
/* Influence of every case weight (summed over the clusters) on the coefficients and on the cumulative baseline
 * subdistribution hazard of sc_fg_fit (ADR-036; Zhang, Zhang & Fine 2011, Appendix C). The data arguments are those of
 * sc_fg_fit. First call with out_time NULL: m receives the number of event times of the cause over the strata. Second call:
 * beta (p); zref (p), the reference of the baseline (the column means of X); out_time, out_stratum, out_cumhaz (m), ordered
 * by stratum, then time, at x = zref and offset 0; infl_beta (C x p) and infl_cumhaz (C x m), C the number of clusters or n.
 * -1 bad shape, -2 invalid values, -3 no event of the cause, -4 a fit failed, -8 combination not available. */
int sc_fg_baseline_influence(int n, int p, const double* entry, const double* time, const int* status, int cause,
                             const double* X, const double* weights, const double* offset, const int* strata,
                             const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                             const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster, int max_iter,
                             double tol, int* m, double* beta, double* zref, double* out_time, int* out_stratum,
                             double* out_cumhaz, double* infl_beta, double* infl_cumhaz, int nthreads);
/* Cumulative incidence of the model of sc_fg_fit for n_new rows of covariates at nt times (any order), with the standard error of
 * sc_fg_baseline_influence + sc_cif_coherent (K = 1, B = 0), without the matrix of all event times. Data arguments as sc_fg_fit; Xnew
 * (n_new x p); offset_new and strata_new (n_new) may be NULL; a stratum without events of the cause gives zeros. Outputs n_new x nt.
 * The results do not depend on nthreads. Codes as sc_fg_baseline_influence. */
int sc_fg_cif_se(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                 const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
                 const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster,
                 int max_iter, double tol, int n_new, const double* Xnew, const double* offset_new, const int* strata_new, int nt,
                 const double* times, double* out_F, double* out_se, int nthreads);
/* Coherent cumulative incidences (ADR-036, cif_coherent.hpp). sc_cif_grid: the sorted distinct values of times_in in
 * [0, tau] and of ng equally spaced times up to tau (out: room for n_in + ng). */
int sc_cif_grid(int n_in, const double* times_in, double tau, int ng, double* out, int* m);
/* Projection of the curves F (n_new x K x T row-major, at the increasing grid times, step functions) on the curves that are
 * non-decreasing and add up to at most one on [0, tau]. out_F, out_G (n_new x K x nt): the curves at the times before and
 * after; out_level (n_new x K): the levels c_k of G_k = min(F_k, c_k); out_removed (n_new): the common removed area. */
int sc_cif_project(int n_new, int K, int T, const double* grid, double tau, const double* F, int nt, const double* times,
                   double* out_F, double* out_G, double* out_level, double* out_removed);
/* The same for K fits of sc_fg_baseline_influence on the same subjects (n_cl clusters), with standard errors of the separate
 * curves and, for B >= 2, symmetric intervals of the projected ones (multiplier draws from the seed or the installed index
 * source). Per fit concatenated: m, p, time, stratum, cumhaz, infl_cumhaz (n_cl x m_k), infl_beta (n_cl x p_k), beta,
 * zref, Xnew (n_new x p_k); offset_new and strata_new (n_new x K) may be NULL; a stratum without a
 * baseline (no event of the cause) gives incidences and standard errors of zero. tau: horizon of the projection; times in
 * [0, tau]; gamma: level of the rule for the tolerance (negative: tolerance zero); level: confidence level. Outputs
 * (n_new x K x nt): out_F, out_se, out_G, out_G_lower, out_G_upper (the last two and out_kappa may be NULL with B = 0);
 * out_level (n_new x K), out_removed and out_kappa (n_new). nthreads threads (here and in sc_fg_baseline_influence, delayed
 * entry or not, without a censoring model) share the work; the results do not depend on their number. */
int sc_cif_coherent(int K, int n_cl, const int* m, const int* p, const double* time, const int* stratum, const double* cumhaz,
                    const double* infl_cumhaz, const double* infl_beta, const double* beta, const double* zref, int n_new,
                    const double* Xnew, const double* offset_new, const int* strata_new, int nt, const double* times, double tau,
                    int B, unsigned long long seed, double gamma, double level, double* out_F, double* out_se, double* out_G,
                    double* out_G_lower, double* out_G_upper, double* out_level, double* out_removed, double* out_kappa, int nthreads);
/* Direct binomial regression of the cumulative incidence at one time tau (plan R8 step 3, ADR-014; binreg.hpp):
 * P(T <= tau, status = cause | x) = mu(x beta + offset), link 0 logit, 1 complementary log-log, 2 log (risk ratios), estimated by inverse
 * probability of censoring weights from a Cox model for the censoring time (p_cens covariates in Z_cens, n x p_cens row-major;
 * p_cens = 0 and Z_cens NULL: no covariates, one Breslow baseline per censoring group). status 0 censored, any other positive
 * code an event. weights (non-negative case weights), offset, cens_group (0-based censoring groups) and cluster (0-based,
 * n_cluster codes; NULL: each subject) may be NULL. Outputs (any may be NULL except beta, p values): var_robust the sandwich with
 * the censoring weights treated as known; var_analytic the exact first-order variance that includes the estimation of the
 * censoring model (summed over clusters); infl its n_cluster x p influence terms; cens_beta (p_cens), cens_var
 * (p_cens x p_cens); ipcw the n weights K_i / G_i(min(X_i, tau)-) (0 for a subject censored before tau). Delayed entry is not
 * supported. -1 bad shape, -2 invalid values, -3 no event of the cause up to tau, -4 the censoring model did not converge. */
int sc_binreg_fit(int n, int p, const double* time, const int* status, int cause, double tau, int link, const double* X,
                  const double* weights, const double* offset, const int* cens_group, int p_cens, const double* Z_cens,
                  const int* cluster, int n_cluster, int max_iter, double tol, double* beta, double* var_robust,
                  double* var_analytic, double* infl, double* cens_beta, double* cens_var, double* ipcw, sc_fit_info* info);
/* Joint direct regression of the incidences of all causes 1..J at the times t_1 < ... < t_M with an exposure of L levels (Tanaka & Scheike 2026,
 * ADR-044; binjoint.hpp). status 0 censored, 1..J cause; level 0..L-1, 0 the reference. effect (J values): 0 risk ratio, 1 odds ratio, 2
 * subdistribution hazard ratio of the levels against the reference, log effect of level a on cause j = e beta_ja, e a row of E (n x pe, first
 * column 1, then effect modifiers); nuisance phi_j = z alpha_j, z a row of Z (n x q, first column 1). constant 1: beta common to the times;
 * 0: one beta per time. Parameters (P = (constant ? 1 : M) J (L - 1) pe + M J q): beta by set, cause, level, column of E; then alpha by time,
 * cause, column of Z. weights, cens_group, p_cens, Z_cens, cluster, var_robust, var_analytic, infl, cens_beta, cens_var: as sc_binreg_fit.
 * ipcw (M x n), n_events (M x J: events of each cause up to each time) and const_test ((J + 1) x 3: Wald chi-square, degrees of freedom and
 * p-value of equal effects at all times, per cause and jointly; NaN unless constant = 0 and M > 1) may be NULL. -1 bad shape, -2 invalid
 * values, -3 a cause without event up to a time (n_events is set), -4 the censoring model did not converge, -5 n P above 2.5e8. */
int sc_binjoint_fit(int n, int J, int L, int M, int constant, const int* effect, const double* time, const int* status, const int* level,
                    const double* times, int pe, const double* E, int q, const double* Z, const double* weights, const int* cens_group,
                    int p_cens, const double* Z_cens, const int* cluster, int n_cluster, int max_iter, double tol, int threads, double* coef,
                    double* var_robust, double* var_analytic, double* infl, double* cens_beta, double* cens_var, double* ipcw,
                    int* n_events, double* const_test, sc_fit_info* info);
/* Risks of sc_binjoint_fit for n new rows (level, E, Z): risk and, when V (P x P) is given, delta-method standard errors se, both
 * n x M x J. -1 bad shape, -2 invalid values, -3 no probabilities for a row (linear predictors beyond the range of double precision). */
int sc_binjoint_predict(int n, int J, int L, int M, int constant, const int* effect, const int* level, int pe, const double* E, int q,
                        const double* Z, const double* coef, const double* V, double* risk, double* se);
/* Standardised risks (g-formula) of the direct binomial models at their fitted times, with influence-function standard errors
 * (survcore/standardise.hpp). The rows of every subject come K times, once with the treatment set to each of its K >= 2 values: X (K x n x p),
 * or level (K x n), E (K x n x pe) and Z (K x n x q). h (n): weights of the target population, NULL for 1. infl (m x P): the influence of every
 * subject (m = n) or cluster (cluster: the row of infl of every subject) on the coefficients, as sc_binreg_fit and sc_binjoint_fit return it; NULL:
 * no standard errors. psi, se: K (x M x J); diff_se, lratio_se: (K - 1) (x M x J), of the difference from and of the log ratio to value 0.
 * -1 bad shape, -2 invalid values, -3 no finite risk for a row. */
int sc_binreg_standard(int n, int p, int K, int link, const double* X, const double* offset, const double* h, const double* beta, int m,
                       const double* infl, const int* cluster, double* psi, double* se, double* diff_se, double* lratio_se);
int sc_binjoint_standard(int n, int J, int L, int M, int constant, const int* effect, int K, const int* level, int pe, const double* E, int q,
                         const double* Z, const double* h, const double* coef, int m, const double* infl, const int* cluster, double* psi, double* se,
                         double* diff_se, double* lratio_se);
/* merge time values whose difference is at most tol times the larger of the two (in place); see time_fix() in expand.hpp */
int sc_timefix(int n, double* v, double tol, int* changed);
/* robust (sandwich) variance V (sum_c U_c U_c') V; U n x p row-major; cl 0-based cluster codes or NULL */
int sc_sandwich(int n, int p, const double* U, const int* cl, int nc, const double* V, double* out);
/* Exact jackknife pseudo-observations (ADR-017). status: 0 censored, 1..K cause; cause in 1..K; type 0 cumulative incidence, 1 survival,
 * 2 restricted mean survival time, 3 restricted mean time lost; times: nt increasing values > 0. theta: n x nt row-major;
 * est (may be null): the nt full-sample estimates. Returns 0, -1 bad dimension or pointer, -2 invalid input. */
int sc_pseudo_obs(int n, const double* time, const int* status, int K, int cause, int type, int nt, const double* times,
                  double* theta, double* est);
/* Independence GEE with a constant variance function, links 0 identity, 1 log, 2 cloglog, 3 logit; X row-major N x p; weights,
 * offset, cluster (0-based codes < n_cluster; null: every row) optional. var_robust: sandwich over clusters; var_model: glm variance
 * (scaled by the dispersion). Returns 0, -1, -2, or -4 when no valid fit was reached. */
/* Corrected variance of the pseudo-observation estimating equation (Overgaard, Parner & Pedersen 2017; ADR-017): the Aalen-Johansen
 * functional is differentiated exactly (Taylor arithmetic). X is (n nt) x p, row i nt + t (subject-major, as the stacked fit), beta the
 * fitted coefficients, weights/offset per stacked row, cluster per subject (0-based, null: subjects). Returns 0, -1, -2 or -4 (singular). */
int sc_pseudo_var_corrected(int n, const double* time, const int* status, int K, int cause, int type, int nt, const double* times, int p,
                            const double* X, const double* beta, int link, const double* weights, const double* offset, const int* cluster,
                            int n_cluster, double* var);
int sc_pseudo_gee(int N, int p, const double* y, const double* X, int link, const double* weights, const double* offset,
                  const int* cluster, int n_cluster, int max_iter, double tol, double* beta, double* var_robust, double* var_model,
                  sc_fit_info* info);


/* Source of random indices. Every random draw of the core (bootstrap resamples, permutations,
   folds) is a uniform index in 0..n-1. With no source installed (the default) it comes from
   splitmix64 started at the seed argument of the call; fn, when installed, is called instead with
   n and must return an integer value in [0, n), and the seed arguments are then not used. The R
   front end installs R_unif_index around each call, so that set.seed() and RNGkind() govern the
   draws. Pass NULL to return to the default. Not thread-safe: install it on the calling thread. */
typedef double (*sc_index_fn)(double n);
void sc_set_index_source(sc_index_fn fn);


/* Residuals at the subjects' own times: type 0 Cox-Snell, 1 martingale, 2 deviance; entry NULL or
   delayed entry times (the cumulative hazard at entry is subtracted). Parametric and cure models. */
int sc_par_residuals(int dist, int aft, int nk, const double* knots, int p, const double* theta, int n, const double* X,
                     const double* time, const double* entry, const int* status, int type, double* out);
int sc_cure_residuals(int dist, int aft, int nk, const double* knots, int pl, int pc, int mixture, const double* theta, int n,
                      const double* Xl, const double* Xc, const double* time, const double* entry, const int* status, int type,
                      double* out);


/* sample covariance of the rows of X (nb x p, row-major) that have no NaN, as stats::cov of the
   complete cases; *nok: the number of rows used (NaN output below 2) */
int sc_cov_complete(int nb, int p, const double* X, double* out, int* nok);


/* the knots splines::ns(x, df = nik + 1 + intercept) chooses: the boundary knots (given in any order when has_bk, otherwise the range of
   x) written sorted to bk[2], and nik interior knots at the type-7 quantiles seq(0, 1, length.out = nik + 2)[-c(1, nik + 2)] of
   the x inside the boundary knots; NaN values of x are skipped. -1 invalid input (n < 1, nik < 0), -2 no finite x, a non-finite
   boundary knot, equal boundary knots or no x inside them */
int sc_ns_knots(int n, const double* x, int nik, int has_bk, double* bk, double* knots);

/* contr.poly(n): the orthonormal polynomial contrasts of n equally spaced levels, out is n x (n - 1), row-major;
   -1 for n < 2 or n > 95 (R's limit) */
int sc_contr_poly(int n, double* out);

/* natural cubic spline basis of the values x (NaN gives a NaN row) as splines::ns(x, knots = knots, Boundary.knots = c(bl, br),
   intercept): out is n x (nknot + 1 + intercept), row-major; linear beyond the boundary knots; knots and boundary knots in any order
   (sorted here, as R does); -1 invalid input, -2 when the knots are not distinct and strictly inside the boundary knots */
int sc_ns_basis(int n, const double* x, int nknot, const double* knots, double bl, double br, int intercept, double* out);


/* breaks of cut(x, breaks = nb - 1) for a number of intervals: seq.int(range(x), length.out = nb) with the ends moved out by
   range / 1000 (a constant x: by |x| / 1000, or 1/1000 for 0); NaN values of x are skipped. out has nb >= 3 entries.
   -1 invalid input, -2 'from' not finite (no value, or -Inf), -3 'to' not finite (+Inf) */
int sc_cut_breaks(int n, const double* x, int nb, double* out);

/* .bincode(x, breaks, right, include.lowest): the 0-based interval of each x (-1 outside the breaks or for NaN). breaks (nb >= 2) must be
   increasing; -1 invalid input or breaks not increasing */
int sc_bincode(int n, const double* x, int nb, const double* breaks, int right, int lowest, int* out);

/* scale(x, center, scale) of an n x p matrix (row-major, n >= 1). center_mode / scale_mode: 0 FALSE, 1 TRUE (the column means without NaN,
   then sqrt(sum(v^2) / max(1, length(v) - 1)) of the centred column without NaN), 2 the given values center_in / scale_in (p each).
   center_out / scale_out receive the values used (untouched for mode 0). -1 invalid input */
int sc_scale(int n, int p, const double* x, int center_mode, const double* center_in, int scale_mode, const double* scale_in, double* out,
             double* center_out, double* scale_out);

/* poly(x, degree) (orthogonal polynomials): out is n x degree (row-major), alpha has degree and norm2 degree + 2 entries, the
   coefficients poly() stores for prediction. -1 invalid input, -2 a missing value, -3 degree not below the number of distinct values
   (or dependent columns), -4 a non-finite value */
int sc_poly_fit(int n, const double* x, int degree, double* out, double* alpha, double* norm2);

/* poly(x, degree, coefs = list(alpha, norm2)) on new values: out is n x degree (a NaN in x gives a row of NaN). -1 invalid input or coefficients */
int sc_poly_predict(int n, const double* x, int degree, const double* alpha, const double* norm2, double* out);


/* least squares smoother y ~ 1 + ns(x, df), as stats::lm(y ~ splines::ns(x, df)), with the fit and
   pointwise limits fit +- z se at the grid; -4 when rank deficient or too few points */
int sc_ns_smooth(int n, const double* x, const double* y, int df, int ng, const double* grid, double z, double* fit, double* lower,
                 double* upper);


/* elementwise prediction formulas. sc_subdist_cif: Fine-Gray cumulative incidence
   1 - exp(-exp(x_i' beta) H_j), nr x nt row-major. sc_log_limits: limits est exp(-+ z se / est)
   of a positive quantity (hazard, cumulative hazard, quantile, RMST); NaN where undefined */
/* covariates measured from their column means for a prediction exp(x'b) H0, when |mean'b| > 100 for one of the nb coefficient vectors (nb x p):
   *shifted = 1 with out_X (n x p) and out_new (m x p); otherwise 0 and the outputs are not written */
int sc_center_covariates(int n, int p, const double* X, int nb, const double* betas, int m, const double* Xnew, double* out_X, double* out_new,
                         int* shifted);
/* linear predictors of K causes (K x nr, changed in place): where the largest of a row exceeds 600 the same amount is taken from every cause */
int sc_limit_predictors(int K, int nr, double* lp);
int sc_subdist_cif(int nr, int p, const double* X, const double* offset, const double* beta, int nt, const double* H, double* out);
int sc_log_limits(int n, const double* est, const double* se, double z, double* lower, double* upper);


/* Toolkit (survcore/toolkit.hpp): the small computations on results, so that no front end computes
   anything itself. sc_elementwise: out = f(x) or f(x, y) for code 1 exp, 2 log, 3 plogis, 4 logit,
   5 qnorm, 6 1 - x, 7 -log x, 8 x - y, 9 x / y, 10 log(x / y), 11 two-sided normal p of x / y,
   12 exp(x) sqrt(y), 13 interval midpoint (x left, y right), 14 -log(max(x, 1e-300)), 15 x y,
   16 sqrt x, 17 x + y, 18 qnorm(1 - x), 19 log((1 - x) / x), 20 exp(-x). sc_reduce: 0 sum, 1 mean,
   2 max |x|, 3 max, 4 min (as R; na_rm leaves out NaN). sc_means: column (or row) means.
   sc_group_means: means within groups. sc_cumsum_rows: running sums along rows, capped at cap >= 0.
   sc_linpred: X beta. sc_ph_predict: survival (mode 0) or cumulative incidence (1) from a cumulative
   baseline. offset (null: 0; one value per row, ADR-011) is added to x beta in sc_subdist_cif, sc_linpred, sc_ph_predict
   and sc_ph_test; non-finite: -2. sc_np_curve_inc: Nelson-Aalen (0), exp(-H) (1) or Kaplan-Meier (2) from counts.
   sc_info_criteria, sc_lr_test, sc_wald_table, sc_se_diag, sc_scaled_schoenfeld: as named. */
int sc_elementwise(int code, int n, const double* x, const double* y, double* out);
int sc_reduce(int code, int n, const double* x, int na_rm, double* out);
int sc_means(int nr, int nc, const double* M, int by_row, int na_rm, double* out);
int sc_group_means(int n, const int* g, const double* x, int G, double* out);
int sc_cumsum_rows(int nr, int nc, const double* M, double cap, double* out);
int sc_linpred(int nr, int p, const double* X, const double* offset, const double* beta, double* out);
int sc_ph_predict(int mode, int nr, int p, const double* X, const double* offset, const double* beta, int nt, const double* H, int by_row, double* out);
int sc_np_curve_inc(int m, const double* d, const double* Y, int mode, double* out);
int sc_info_criteria(int n, const double* ll, const double* k, const double* nobs, double* aic, double* bic);
int sc_lr_test(int n, const double* ll1, const double* ll0, const double* df, double* stat, double* p);
int sc_wald_table(int n, const double* est, const double* se, double z, const int* expo, double* lo, double* hi, double* zs,
                  double* p, double* eest, double* elo, double* ehi);
int sc_se_diag(int p, const double* V, double* out);
int sc_scaled_schoenfeld(int nd, int p, const double* S, const double* V, const double* beta, double* out);
/* dfbeta (scaled == 0) or dfbetas (scaled != 0, columns divided by sqrt(V_jj)): out (n x p) = U V, U = n x p score residuals,
 * V = p x p inverse information. Cain & Lange (1984); Reid & Crepeau (1985); Therneau & Grambsch (2000), sec. 7.1 (D = U I^-1). */
int sc_dfbeta(int n, int p, const double* U, const double* V, int scaled, double* out);
/* residuals from cumulative hazards H (minus that at entry): type 0 Cox-Snell, 1 martingale, 2 deviance;
   with the martingale residuals given in place of H: 3 deviance, 4 Cox-Snell */
int sc_hazard_residuals(int n, const double* H, const int* status, int type, double* out);
/* sc_count_at_risk: out[j] = the number of x[i] >= t[j] (numbers at risk at the times t), as R's sum(x >= t[j]);
   NaN where t[j] is NaN or any x[i] is NaN (R gives NA), 0 when n = 0. sc_which_extreme: the 0-based index of the first smallest
   (want_max = 0) or largest (want_max = 1) value of x, NaN left out, as R's which.min / which.max; -1 when every value
   is NaN or n = 0 (R: integer(0)) */
int sc_count_at_risk(int n, const double* x, int nt, const double* t, double* out);
int sc_which_extreme(int n, const double* x, int want_max, int* out);


/* Landmark data set (van Houwelingen 2007; Putter & Spitoni 2018): rows with time > s (and entry <= s when entry is given), time measured from s, cut at
   s + horizon when horizon > 0 and finite (later times become horizon, status 0). idx 0-based, outputs of length n; -2: bad time or status. */
int sc_landmark_select(int n, const double* entry, const double* time, const int* status, double s, double horizon, int* idx,
                       double* out_time, int* out_status, int* m);

/* Stacked landmark data (Liu et al. 2019, arXiv:1904.09002, sec. 2.4): for each of the nlm landmarks the subjects with time > s (and entry <= s),
   original time scale, entry = s, cut at s + horizon (status 0) when horizon > 0 and finite. idx: 0-based row; lm: 0-based landmark index;
   outputs of length n * nlm. -1: bad shape; -2: bad time, status or entry. */
int sc_landmark_stack(int n, const double* entry, const double* time, const int* status, int nlm, const double* landmarks, double horizon,
                      int* idx, int* lm, double* out_entry, double* out_time, int* out_status, int* m);

/* Last observation carried forward (van Houwelingen 2007): for each query (q_id, q_time) the 0-based record of subject q_id with the largest rtime <= q_time
   (the later record among ties), -1 if none. id: 0-based codes < nid. -1: bad shape; -2: code out of range or non-finite time. */
int sc_locf_rows(int n, const int* id, const double* rtime, int nid, int nq, const int* q_id, const double* q_time, int* out_row);


/* grids as R: kind 0 seq(from, to, length.out = n), 1 seq(from, to, by), 2 pretty(c(from, to), n);
   call with cap = 0 for *m, then with an array of that length. sc_elementwise codes 21 |x - y|,
   22 signif(x, y), 23 round(x) (halves to even, as R); the operators and functions of a formula, as R
   (NaN is NA; a logical is 0, 1 or NaN): 24 x ^ y (R_pow, x ^ 2 = x * x), 25 x %% y, 26 x %/% y, 27 log1p(x),
   28 log2(x), 29 log10(x), 30 log(x, base y), 31 |x|, 32 x == y, 33 x != y, 34 x < y, 35 x > y, 36 x <= y,
   37 x >= y, 38 x & y, 39 x | y, 40 !x, 41 -x; the functions round, floor, ceiling, pmin and pmax of a formula: 42 round(x, digits y)
   (R >= 4.0.0: the closer of the two candidates, ties to the even one), 43 floor(x), 44 ceiling(x), 45 pmin(x, y),
   46 pmax(x, y), 47 pmin(x, y, na.rm = TRUE), 48 pmax(x, y, na.rm = TRUE) (a chain of the two-value codes gives the n-ary result) */
int sc_grid(int kind, double from, double to, double by, int n, int cap, double* out, int* m);


/* hazard increments dH0 exp(LP) of rows on a grid of times, from a stratified cumulative baseline */
int sc_hazard_increments(int nb, const double* btime, const double* bcum, const int* bstr, int nr, const int* rstr, int m,
                         const double* tj, const double* LP, int lp_by_time, double* out);


/* covariates (0-based, in *out) that are linear combinations of the others and of the constant:
   QR with column pivoting of the centred, unit-length columns, tolerance tol (1e-7 as lm()).
   Every fit (Cox, Fine-Gray, parametric, cure) also scales covariates internally by powers of two,
   so very large or very small scales do not harm convergence; results are returned on the
   original scale (survcore/scaling.hpp). */
int sc_collinear(int n, int p, const double* X, double tol, int* out, int* ndep);
/* the same, also of the indicators of the strata (codes 0..S-1; S = 0: none): a covariate that does not vary within the strata has no
   effect that can be estimated next to a baseline hazard per stratum */
int sc_collinear_strata(int n, int p, const double* X, const int* strata, int S, double tol, int* out, int* ndep);
/* is_far[j] = 1: the mean of column j exceeds 16 of its standard deviations (a calendar year, for example). The direct fits centre such
   covariates internally when every baseline absorbs the shift (Gompertz, three-parameter Gompertz, Weibull, spline:
   survcore/direct_centre.hpp); the other baselines are not closed under a shift and depend on the origin of the covariates. */
int sc_far_columns(int n, int p, const double* X, int* is_far);



/* Time-dependent ROC curve with incident cases and static controls (Cai et al. 2003): binary regression of
   TPR_t(y) = g(alpha' eta(t) + h(y)), FPR(y) = P(Y >= y | T > tau). status: 0 censored, 1 event; pred: M markers of n
   values each; link: 0 probit, 1 logit; basis: 0 powers of log t, 1 powers of t (degree 1..3); rho >= 0: weight of the
   subjects censored before tau; trim: share of the marker distribution left out at each end of the slope estimation;
   times <= tau. Curves in the slots r*nt+j of size n+1 (as sc_roc_id), ne event times up to tau with AUC eauc[r*n+j] (null: not computed),
   coef[r*degree+k], base[r*n+k] = h at the k-th largest distinct marker value. Returns -2 invalid values, -3 no case or
   no control, -4 the estimate cannot be computed. */
int sc_roc_static(int n, const double* time, const int* status, int M, const double* pred, const double* cw, int link,
                  int basis, int degree, double rho, double trim, double tau, int nt, const double* times, int* m, double* thr,
                  double* sens, double* spec, double* auc, int* ne, double* etime, double* eauc, double* coef, double* base);

/* ---------------- further performance measures (survcore/assess.hpp) ----------------
 * Case weights and clusters (docs/ASSESS_WEIGHTS_CLUSTER.md): every function below takes cw (case weights, length n, null: 1; finite, non-negative,
 *   positive sum, else -2) and the functions that return standard errors also cluster (codes 0 <= c < n, length n, null: every subject its own
 *   cluster; else -2). The estimate is that of the data set in which subject i is repeated cw_i times; standard errors are cluster-summed
 *   influence functions (a standard error is NaN with fewer than two clusters). With cw and cluster null the results are those of earlier versions.
 * sc_assess: M models (risk[(m * nt + j) * n + i]) at nt times; out[(m * nt + j) * 19 + c] with c =
 *   0 Brier, 1 Brier without covariates, 2 IPA, 3 AUC, 4 calibration error (risk groups), 5 se(Brier),
 *   6 se(AUC), 7 O/E, 8-9 its interval (z), 10 ICI, 11 E50, 12 E90, 13 Brier minus that of the
 *   reference model (lowest Brier at that time, ref[j], 0-based, -1 if none), 14 its se, 15 p-value,
 *   16 AUC minus that of the reference, 17 its se, 18 p-value, 19-20 interval of the Brier score,
 *   21-22 interval of the AUC (estimate -/+ z se, within [0, 1]); 23 columns. Standard errors from
 *   influence functions. cens_type (also in sc_assess_integrated): 0 = the censoring weights are taken as known (conservative; riskRegression
 *   conservative = TRUE); otherwise the influence of the estimation of the censoring distribution is included (Blanche et al. 2013; riskRegression
 *   conservative = FALSE), for the weights of sc_ipcw_weights of the same type: 1 marginal Kaplan-Meier (W null), 2 Kaplan-Meier within strata
 *   (W given, cens_strata codes 0, 1, ...), 3 Cox model on the cens_p columns of cens_X (n x cens_p, row-major; cens_strata optional; W given).
 *   Other values, or arguments that do not fit the type: -1.
 *   mask (bits): 1 = Brier block (columns 0-2, 5, 13-15, 19-20), 2 = AUC block (3, 6, 16-18, 21-22), 4 = calibration block (4, 7-12);
 *   + 8 = the calibration block without the smooth curve (10-12 NaN), + 16 = without the groups (4 NaN), for callers that use sc_smooth_calibration, sc_calibration;
 *   the columns of the blocks not asked for are NaN; 7 = all. The reference model of ref is the lowest Brier score (highest AUC without bit 1).
 * sc_concordance: C index of `interest` (uno bit 1: Harrell (0) or Uno (1); bit 2: a control censored at the time of a case is
 *   compared (0, survival::concordance) or not (2, Wolbers et al. 2014 eq. 3.4; with Uno, gown must be null); uno = 0..3; event
 *   times <= tau; Wolbers with competing causes): out (8) = C, se, concordant, discordant, tied (weighted), pairs, and the
 *   interval C -/+ z se within [0, 1]; dfbeta (n, may be null) the infinitesimal-jackknife influence
 *   of every subject; without a comparable pair all are NaN except the counts.
 * sc_mean_curve: time average of y on the grid (trapezoids over the finite points / their range).
 * sc_net_benefit: net benefit of the predicted risks and of treating all, at m thresholds.
 * sc_smooth_calibration: ICI, E50, E90 (out) and the calibrated risk of every subject (observed,
 *   may be null); returns 1 when the calibration model cannot be fitted (out NaN). With ngrid > 0, grid_obs[g] is the calibrated risk of the fitted
 *   curve at the predicted risk grid[g] (NaN when it cannot be fitted); ngrid = 0: grid and grid_obs may be null. */
int sc_assess(int n, const double* time, const int* cause, int interest, int nt, const double* times, int M,
              const double* risk, int groups, double z, double* out, int* ref, const double* W, int mask,
              const double* cw, const int* cluster, int cens_type, int cens_p,
              const double* cens_X, const int* cens_strata);
int sc_concordance(int n, const double* time, const int* cause, int interest, const double* risk, double tau, int uno,
                   double z, double* out, double* dfbeta, const double* gown, const double* cw, const int* cluster);
/* sc_assess_integrated: integrated Brier score over the increasing horizons times (nt >= 2, trapezoids, divided by the range) of M models
 *   (risk[(m * nt + j) * n + i], as sc_assess); out[m * 9 + c] with c = 0 IBS, 1 se, 2-3 interval (z), 4 IBS of the model without
 *   covariates, 5 integrated IPA, 6 IBS minus that of the reference model (lowest IBS, ref, 0-based, -1 if none), 7 its se, 8 its p-value.
 *   W as in sc_assess (null: marginal Kaplan-Meier weights). Graf et al. (1999); the standard error is an extension (influence function). */
int sc_assess_integrated(int n, const double* time, const int* cause, int interest, int nt, const double* times, int M,
                         const double* risk, double z, double* out, int* ref, const double* W,
                         const double* cw, const int* cluster, int cens_type, int cens_p,
                         const double* cens_X, const int* cens_strata);
/* Inverse probability of censoring weights W[j * n + i] at the horizons times[j] and gown[i] = G_i(X_i-): type 0 marginal Kaplan-Meier,
   type 1 Kaplan-Meier within strata (codes 0, 1, ...), type 2 Cox model for the censoring time on the p columns of X (Breslow baseline,
   stratified when strata is not null). Pass W to sc_assess (W null: the marginal weights) and gown to sc_concordance (Uno). -5: the
   censoring model did not converge; -7: a censoring survival is zero where it is needed. */
int sc_ipcw_weights(int n, const double* time, const int* cause, int type, int p, const double* X, const int* strata, int nt,
                    const double* times, double* W, double* gown, const double* cw);
/* sc_roc: time-dependent ROC curve of the predicted risks pred at time t (Blanche et al. 2013), thr/sens/spec of size n + 1 each; *m = number of
 * points, listed from the highest threshold (sens 0, spec 1) down; the threshold classifies as positive a risk larger than it. W as one column of
 * sc_ipcw_weights (null: marginal Kaplan-Meier weights). *m = 0 when there is no case or no control (returns 0). */
int sc_roc(int n, const double* time, const int* cause, int interest, const double* pred, double t, const double* W,
           int* m, double* thr, double* sens, double* spec, const double* cw);
int sc_mean_curve(int m, const double* grid, const double* y, double* out);
/* sc_roc_cd: time-dependent ROC curves (cumulative cases, dynamic controls) of M predictors at nt times; pred[(r * nt + j) * n + i] is
   predictor r of subject i at time j (predicted risks differ between times; a marker is repeated).
   estimator 0 inverse probability of censoring weighting (Blanche et al. 2013), 1 Kaplan-Meier, 2 nearest neighbour with span in
   (0, 1) (Heagerty, Lumley & Pepe 2000); 3 recursive and 4 Cox model-based (Chambless & Diao 2006; -4: the Cox model of the
   predictor cannot be fitted), 5 weighted with a kernel of span in (0, 1) (Li, Greene & Hu 2018), survcore/roc_surv.hpp;
   1 to 5 take one event type (-6 otherwise). controls 0: every subject who is not a case,
   1: the event-free subjects only (estimator 0). W (n * nt), cens_type, cens_p, cens_X, cens_strata as in sc_assess (estimator 0).
   m[r * nt + j] points of curve (r, j), written from index (r * nt + j) * (n + 1) of thr, sens, spec, ppv, npv (size M * nt *
   (n + 1)); m = 0 without a case or a control. auc[r * nt + j] area under the curve; cov[(j * M + r) * M + s] covariance of the
   AUCs at time j from their influence functions (NaN for estimators 1 and 2). Sources per estimator: survcore/roc.hpp. */
int sc_roc_cd(int n, const double* time, const int* cause, int interest, int M, const double* pred, int nt, const double* times,
              int estimator, double span, int controls, const double* W, const double* cw, const int* cluster, int cens_type,
              int cens_p, const double* cens_X, const int* cens_strata, int* m, double* thr, double* sens, double* spec,
              double* ppv, double* npv, double* auc, double* cov, double* aif);
/* Permutation tests of the equality of two ROC curves (survcore/roc_more.hpp): paired = 1, Venkatraman & Begg (1996), markers
 * x1, x2 of the n1 subjects of y1 (y2, n2 ignored; exchange = 1 exchanges the values, 0 the ranks); paired = 0, Venkatraman
 * (2000), two independent samples. B permutations (seed; the source of sc_set_index_source when set); perm[B] may be null.
 * -2: a value of the markers not finite; -3: a sample without cases or without controls. */
int sc_roc_venkatraman(int n1, const int* y1, const double* x1, int n2, const int* y2, const double* x2, int paired,
                       int exchange, int B, unsigned long long seed, double* stat, double* p, double* perm);
/* Multiclass AUC of Hand & Till (2001): y codes 0..c-1; P[n * ncol] row-major with ncol = c (column i: probability or score of
 * class i) or ncol = 1 (one marker, ordered classes); cw may be null. a[c * c]: A(i|j) at a[i * c + j]; M: mean over pairs.
 * -3: a class without a subject of positive weight. */
int sc_roc_multiclass(int n, int c, const int* y, int ncol, const double* P, const double* cw, double* a, double* M);
/* The empirical curves of the ordered pairs of classes, the pairs one after the other: with ncol = c the pairs (cases i, controls j), i < j, in lexicographic
 * order, then (cases j, controls i); with one marker (cases j, controls i), i < j. m[pairs]: the number of points of every pair. sens, spec: room for
 * (ncol == 1 ? 1 : 2) * ((c - 1) * n + c * (c - 1) / 2) values. -3: a class without a subject of positive weight. */
int sc_roc_pairs(int n, int c, const int* y, int ncol, const double* P, const double* cw, int* m, double* sens, double* spec);
/* Power of tests of ROC indices (survcore/roc_more.hpp). design 0 one curve, 1 independent, 2 paired; method 0 Hanley &
 * McNeil (1982; index 0, designs 0-1), 1 Obuchowski & McClish (1997); index 0 AUC, 1 partial AUC between the false positive
 * rates c1, c2, 2 sensitivity at the false positive rate c1 (ref, alt sensitivities, tested as normal quantiles); solve 0 number of cases,
 * 1 power, 2 detectable alt. par[13] = ref, alt, b_ref, b_alt, controls per case, alpha, sides, power, cases, c1, c2,
 * correlation in controls, correlation in cases. out[8] = cases, controls, unrounded cases, power, alt, V0, V1, ref (V0, V1
 * NaN for method 0). -3: no solution. */
int sc_roc_power(int design, int method, int index, int solve, const double* par, int npar, double* out);
/* Youden cut-off from a model of the marker (Fluss et al. 2005): method 0 normal, 1 Box-Cox transformed normal (x > 0), 2
 * Gaussian kernel. out[8] = cut-off, J, sensitivity, specificity of the model, empirical sensitivity and specificity at the
 * cut-off (positive: x > cut-off), lambda (method 1), 0. -3: fewer than 2 cases or controls; -4: the cases do not have the
 * larger mean (methods 0, 1); -5: a bandwidth is zero. */
int sc_roc_cutpoint(int n, const int* y, const double* x, int method, double* out);
/* Corrected P value of the minimum P value approach (Altman et al. 1994) from the chi-square statistic, eps in (0, 0.5). */
int sc_roc_pmin_adjust(double chi2, double eps, double* p);
/* ROC curves with covariates (survcore/rocreg.hpp). y 0/1, x the marker (larger = case), Z the n x p design whose first column
 * is the intercept, Znew nz rows of it, fpr[ng] false positive rates, sens[nz * ng] row-major. -2: non-finite value or rate
 * outside [0, 1]; -3: a sample without cases or controls; -4: a design not of full rank or a marker without residual variation.
 * sc_rocreg_induced (Pepe 2003, sec. 6.3): errors 0 normal, 1 empirical; beta[2 p] controls then cases, sigma[2], ab[nz * 2].
 * sc_roc_adjusted (Janes & Pepe 2009): method 0 stratified (strata codes 0..K-1; -3 also a case stratum without controls),
 * 1 linear location with normal errors, 2 with empirical errors; sens[ng], placement[n] (NaN for controls; may be null).
 * sc_rocreg_glm (Alonzo & Pepe 2002): link 0 probit, 1 logit, t[nt] rates in (0, 1); coef[p + 1]; -5: no convergence. */
int sc_rocreg_induced(int n, const int* y, const double* x, int p, const double* Z, int errors, int nz, const double* Znew, int ng,
                      const double* fpr, double* beta, double* sigma, double* sens, double* auc, double* ab);
int sc_roc_adjusted(int n, const int* y, const double* x, int p, const double* Z, const int* strata, int method, int ng,
                    const double* fpr, double* sens, double* auc, double* placement);
int sc_rocreg_glm(int n, const int* y, const double* x, int p, const double* Z, int errors, int link, int nt, const double* t,
                  int nz, const double* Znew, int ng, const double* fpr, double* coef, double* sens, double* auc, int* iter);
/* Covariate-specific time-dependent ROC curves (Song & Zhou 2008): status 0/1, X n x q without intercept (q may be 0), Xnew
 * nz x q, definition 0 cumulative, 1 incident; beta[1 + q] Cox coefficients (marker first), alpha[q + 1] of the marker on the
 * covariates (intercept first); sens[(r * nt + j) * ng], auc[r * nt + j]. -3: no event; -5: the Cox model cannot be fitted. */
int sc_rocreg_surv(int n, const double* time, const int* status, const double* x, int q, const double* X, int definition, int nt,
                   const double* times, int nz, const double* Xnew, int ng, const double* fpr, double* beta, double* alpha,
                   double* sens, double* auc);
/* sc_roc_simband: simultaneous bands of AUC(t) over nt times for M predictors and of their differences (Blanche et al. 2013,
 * sec. 3.7) from the influence functions aif[(r * nt + j) * n + i] of sc_roc_cd (estimator 0) and the AUCs auc[r * nt + j]:
 * B >= 100 normal multiplier draws (seed; the source of sc_set_index_source when set). cluster: codes 0 <= c < n or null.
 * With S = M + M (M - 1) / 2 curves (predictors, then pairs r < s): lower, upper [s * nt + j], crit[s]. */
int sc_roc_simband(int n, int M, int nt, const double* aif, const int* cluster, const double* auc, double level, int B,
                   unsigned long long seed, double* lower, double* upper, double* crit);
/* sc_roc_id: time-dependent ROC curves with incident cases and dynamic controls (Heagerty & Zheng 2005; competing risks Saha &
 * Heagerty 2010) of M markers (pred[r * n + i], larger = higher risk) at nt times. entry, cw may be null. method 0 Cox
 * (constant coefficient), 1 local linear smooth of the scaled Schoenfeld residuals, 2 local linear partial likelihood; span in
 * (0, 1] for methods 1 and 2. Curves as sc_roc_cd with slots r * nt + j (m, auc, gamma of size M * nt; thr, sens, spec of size
 * M * nt * (n + 1)). ne, etime[n]: the distinct event times of the cause; eauc, egamma [r * n + j]: AUC(t) and coefficient
 * there; conc[r]: concordance up to tau (NaN with competing events); eauc null: these three are not computed. -2: invalid values or span; -3: no event of the cause;
 * -4: the Cox model of the marker cannot be fitted. */
int sc_roc_id(int n, const double* entry, const double* time, const int* cause, int interest, int M, const double* pred,
              const double* cw, int method, double span, double tau, int nt, const double* times, int* m, double* thr,
              double* sens, double* spec, double* auc, double* gamma, int* ne, double* etime, double* eauc, double* egamma,
              double* conc);
/* sc_roc_contrast: from M AUCs and their covariance matrix: ci[r * 3 + 0..2] se, lower, upper (normal quantile z, truncated to
   [0, 1]); cmp[q * 5 + 0..4] for the pairs r < s: difference, se, lower, upper, two-sided p (DeLong et al. 1988; Blanche et al. 2013). */
int sc_roc_contrast(int M, const double* auc, const double* cov, double z, double* ci, double* cmp);
/* sc_roc_binary: empirical ROC curves, AUCs and their covariance matrix for a binary outcome y (0/1) and M predictors
 * pred[r * n + i] (larger = more likely y = 1); DeLong, DeLong & Clarke-Pearson (1988). Curve r occupies positions r * (n + 1) ...
 * of thr/sens/spec (size M * (n + 1)), m[r] points, from the highest threshold down; positive means pred >= thr. auc[M], cov[M * M].
 * cw: case weights (null: 1), cluster: codes 0 <= c < n (null: none); with either, the covariance is the cluster-summed
 * influence-function form (extension). -3: no case or no control. */
int sc_roc_binary(int n, const int* y, int M, const double* pred, const double* cw, const int* cluster, int* m, double* thr,
                  double* sens, double* spec, double* auc, double* cov);
/* sc_roc_smooth: smoothed ROC curve of one predictor x (larger = more likely y = 1) for a binary outcome y (0/1).
 * method 1: binormal by maximum likelihood (Metz, Herman & Shen 1998); 2: kernel-smoothed with the biweight kernel (Zou, Hall &
 * Shapiro 1997), bandwidths multiplied by adjust (> 0; used by method 2 only). The curve has *m points (<= maxpts, which must
 * be >= SC_ROC_SMOOTH_PTS), from (sens 0, spec 1) to (1, 0); thr is NaN for method 1. ppv, npv at the prevalence of the data.
 * par[8]: area, its standard error, lower and upper limit at level; method 1: a, b and their standard errors (interval of the
 * area: area +- z se); method 2: bandwidth of controls and of cases, NaN, NaN (standard error of the empirical area, DeLong et
 * al. 1988, interval on the scale -log(1 - area)). -3: no case or no control; -4: no binormal estimate (complete separation,
 * fewer than three runs or no convergence); -5: a group with fewer than two values or without spread (method 2). */
#define SC_ROC_SMOOTH_PTS 5200
int sc_roc_smooth(int n, const int* y, const double* x, int method, double adjust, double level, int maxpts, int* m, double* thr,
                  double* sens, double* spec, double* ppv, double* npv, double* par);
/* Analytic intervals of the kernel curve of sc_roc_smooth method 2 (same y, x, adjust), Zou, Hall & Shapiro (1997), sec. 3-4.
 * sc_roc_kernel_band: at the np false positive rates fpr (0 <= fpr <= 1) the smoothed sensitivity and its interval on the logit
 * scale, eq. (4)-(6); NaN at fpr 0 and 1 and where the sensitivity is 0 or 1.
 * sc_roc_kernel_points: at the nt thresholds (not NaN) out[8 i + c] = sensitivity, specificity, ppv, npv, lower and upper limit
 * of the sensitivity, lower and upper limit of the specificity (the confidence rectangle; each side at level).
 * sc_roc_kernel_partial: for the partial area `area` over lo..hi of the specificity (focus 0) or the sensitivity (focus 1, the
 * mirrored curve): out[5] = standard error, eq. (8), lower and upper limit on the scale -log(width - area), and the limits of
 * the standardised area of McClish (1989); NaN when they are not defined. Errors as sc_roc_smooth. */
int sc_roc_kernel_band(int n, const int* y, const double* x, double adjust, double level, int np, const double* fpr, double* sens,
                       double* lower, double* upper);
int sc_roc_kernel_points(int n, const int* y, const double* x, double adjust, double level, int nt, const double* thresholds,
                         double* out);
int sc_roc_kernel_partial(int n, const int* y, const double* x, double adjust, double level, int focus, double lo, double hi,
                          double area, double* out);
/* sc_roc_cutoff: index of the chosen point of a ROC curve (m points). criterion 0 Youden, 1 closest to (0, 1), 2 accuracy at
 * prevalence params[0], 3 smallest misclassification cost (cost of a false negative relative to a false positive params[1],
 * prevalence params[0]), 4 largest specificity with sens >= params[2], 5 largest sensitivity with spec >= params[2].
 * 6 sens = spec, 7 largest min(sens, spec), 8 largest product, 9 largest diagnostic odds ratio, 10 largest Kappa, 11 minimax,
 * 12 target PPV, 13 target NPV, 14 PPV = NPV, 15 predictive curve closest to (0, 1), 16 largest chi-square (minimum P value).
 * params (prevalence, cost, target) for criteria 0-5 and (prevalence, cost, target, cases, controls, eps) for 6-16.
 * *index = -1 and *value = NaN when no point qualifies. */
int sc_roc_cutoff(int m, const double* sens, const double* spec, int criterion, const double* params, int* index,
                  double* value);
/* sc_roc_at_spec: out[g] = largest sensitivity among the m points with spec >= grid[g] (NaN when none), g < ng. */
int sc_roc_at_spec(int m, const double* sens, const double* spec, int ng, const double* grid, double* out);
/* sc_roc_partial: partial area of one ROC curve (m points from sens 0 / spec 1 to sens 1 / spec 0) over the range [lo, hi] of
 * the specificity (focus 0) or the sensitivity (focus 1); McClish (1989); time-dependent curves (not necessarily monotone):
 * extension, ADR-034. out[2]: the area and its standardised value
 * 0.5 * (1 + (area - chance) / (largest - chance)). -2: range outside 0 <= lo < hi <= 1 or a curve that does not join the two corners. */
int sc_roc_partial(int m, const double* sens, const double* spec, int focus, double lo, double hi, double* out);
int sc_net_benefit(int n, const double* time, const int* cause, int interest, const double* pred, double t, int m,
                   const double* thr, double* nb, double* nb_all, const double* cw);
int sc_smooth_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t,
                          double* observed, double* out, const double* cw, int ngrid, const double* grid, double* grid_obs);
/* sc_binary_calibration: calibration of predicted probabilities of a binary outcome y (0/1): logistic models of the outcome on the logit of the
 *   prediction (Steyerberg et al. 2004; Austin et al. 2020, sec. 2). cw: case weights, cluster: codes 0 <= c < n (both may be null; either gives
 *   robust standard errors). out[11]: ICI, E50, E90; calibration slope, se, interval (z); calibration in the large (intercept with the slope
 *   fixed at 1), se, interval; NaN where undefined (the slope when the predictions are constant or separate the outcome). observed (n, may be null),
 *   grid/grid_obs as sc_smooth_calibration. Returns 1 when the smooth curve cannot be fitted (the other numbers are still given), -3 without
 *   a case or a control. */
int sc_binary_calibration(int n, const int* y, const double* pred, double z, const double* cw, const int* cluster, double* observed, double* out,
                          int ngrid, const double* grid, double* grid_obs);
/* sc_pseudo_calibration: smooth calibration by jackknife pseudo-values of the Aalen-Johansen estimate and a nearest-neighbourhood
 *   smoother (Gerds, Andersen & Kattan 2014). bandwidth in (0, 1] on the scale of the empirical distribution of the predictions
 *   (<= 0 or NaN: direct plug-in choice). observed, pseudo (n, may be null): calibrated risk and pseudo-value of every subject;
 *   out[4]: ICI, E50, E90, bandwidth used; grid/grid_obs as sc_smooth_calibration. Returns 1 when the curve cannot be formed. */
int sc_pseudo_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t, double bandwidth,
                          double* observed, double* pseudo, double* out, int ngrid, const double* grid, double* grid_obs);

/* ---------------- Sample size and power (R8b) ---------------- */
/* sc_power_events: events for a power, or power for a number of events, of a two-group comparison. method 0 Schoenfeld (1983) eq. (1)
 * (also Pintilie 2002 eq. 3, Latouche et al. 2004 eq. 3-5 with vif), 1 Freedman (1982) formula (2) (p_alloc 0.5 and vif 1 only, else
 * -8), 2 Hsieh & Lavori (2000) eq. (2), a covariate that need not be binary (p_alloc is then its variance, > 0; hr per unit).
 * p_alloc: proportion in one group (methods 0, 1); sides 1 or 2; vif >= 1 variance inflation 1/(1 - rho^2) or 1/(1 - R^2). Exactly
 * one of power and events is NaN: out[0] events (not rounded), out[1] power. */
int sc_power_events(int method, double hr, double p_alloc, double alpha, int sides, double power, double events, double vif,
                    double* out);
/* sc_power_size: one row of a closed-form design in one call: sc_power_events and n = d / P. method 0 Schoenfeld, 1 Freedman, two
 * groups with allocation ratio (experimental per control), P = (1 - q) pc + q pe, q = ratio / (ratio + 1); sd_x not NaN: one covariate
 * of that standard deviation (Hsieh & Lavori 2000; method 0, ratio 1, pe = pc, no groups). vif = 1/(1 - r2) if r2 != 0, else
 * 1/(1 - rho^2). Exactly one of power, events, n is given (others NaN); pc, pe NaN: probabilities unknown (n refused). out[10]: power,
 * events, n_total, n_control, n_experimental, P, events rounded up, n_control and n_experimental rounded up, n_total rounded (sum of
 * the rounded groups, or n_total rounded up without groups); missing values NaN. */
int sc_power_size(int method, double hr, double ratio, double sd_x, double rho, double r2, double alpha, int sides, double power,
                  double events, double n, double pc, double pe, double* out);
/* sc_power_event_prob: probability of an observed event of each cause by the analysis under uniform accrual over [0, a] and further
 * follow-up f; piecewise-constant cause-specific hazards haz[j * ncause + c] on [cut[j], cut[j + 1]) (cut[0] = 0), loss hazards loss[j]
 * (null: none). integ 0 Simpson's rule (Schoenfeld 1983 sec. 2.1), 1 exact. sub_hr != 1: probability of cause 0 for the group whose
 * subdistribution hazard is sub_hr times this one (prob[c > 0] = NaN; loss must be null). Pintilie (2002) eq. (5)-(7). */
int sc_power_event_prob(int k, const double* cut, const double* haz, int ncause, const double* loss, double a, double f, int integ,
                        double sub_hr, double* prob);

/* sc_power_lakatos: log-rank sample size (power NaN on input: n given) or power (n NaN) from the Markov model of Lakatos (1988):
 * m intervals of widths dt; nstrata strata with shares strata_w (sum 1); rates at [s * m + i]: hE (experimental), hC (control), loss,
 * noncomp (experimental to control rate), dropin (control to experimental rate; null: 0); rate_type 0 hazards, 1 probabilities per
 * unit time (< 1); accrual: entry probabilities per calendar interval (sum 1; null: simultaneous entry); w: Tarone-Ware weights per
 * interval (null: 1, the log-rank); q: experimental share. out[5]: deaths, total n, power, P_E, P_C. seq (null or m * nstrata * 14):
 * t_end, control L, E, AE, AC, experimental L, E, AE, AC, gamma, xi, rho, theta, phi. -3: no deaths or no difference. */
int sc_power_lakatos(int m, const double* dt, int nstrata, const double* strata_w, const double* hE, const double* hC,
                     const double* loss, const double* noncomp, const double* dropin, int rate_type, const double* accrual,
                     const double* w, double q, double alpha, int sides, double power, double n, double* out, double* seq);
/* sc_power_sim: power (n given, power NaN) or sample size (power given, n NaN; n0 the start of the search or NaN) of a two-group or
 * one-covariate comparison by simulation of the trial and of its analysis (survcore/power_sim.hpp). type 0 one event type, 1
 * cause-specific, 2 subdistribution; test 0 log-rank, 1 Cox score, 2 Cox Wald, 3 Gray, 4 Fine-Gray Wald (type 0, 1: tests 0-2; type 2:
 * tests 3-4; 5 difference of the restricted mean survival times at tau, estimator rmst_est 0 Royston-Parmar 3 df or 1 Kaplan-Meier,
 * type 0 with groups, one stratum, no switches). m pieces starting at cut (cut[0] = 0); nstrata strata with shares strata_w (sum 1); per stratum s and piece j at [s * m + j]:
 * h1 control hazard of the compared cause, h2 competing hazard (types 1, 2; null for type 0), loss, noncomp, dropin (null: 0); hr[j]
 * the hazard ratio of each piece (per unit of the covariate when sd_x is not NaN). q experimental share; sd_x not NaN: one normal
 * covariate instead of groups (type 0, tests 1-2); corr != 0: an other covariate with that correlation in the analysis (tests 1, 2, 4).
 * Uniform entry over [0, accrual], analysis at accrual + followup. nsim trials, each seeded from the index source (seed when none is
 * installed). out[11]: power, Monte Carlo se, mean events, quartiles of the events, failed fits, n, experimental n (NaN without
 * groups), rejections, evaluations of the search. Returns 0, -1, -2, -5 (no n up to 2^24 reaches the power), -8 (combination not
 * available: test and type, strata with test 4, noncompliance or drop-in with type 2 or sd_x, sd_x with groups' tests or types 1-2,
 * corr with tests 0 and 3). */
int sc_power_sim(int type, int test, int m, const double* cut, int nstrata, const double* strata_w, const double* h1, const double* h2,
                 const double* hr, const double* loss, const double* noncomp, const double* dropin, double q, double sd_x, double corr,
                 double accrual, double followup, double alpha, int sides, double power, double n, double n0, int nsim,
                 double tau, int rmst_est, unsigned long long seed, double* out);
/* sc_power_rmst: sample size (n NaN, power given) or power (power NaN, n given) of the comparison of the restricted mean
 * survival times of two groups at each of nt horizons tau (0 < tau <= accrual + followup), Royston & Parmar (2013)
 * (survcore/power_rmst.hpp): m pieces starting at cut (cut[0] = 0), control hazard h0, hazard ratio hr and loss hazard loss
 * (null: none) per piece; ratio = n1 / n0; uniform entry over [0, accrual], analysis at accrual + followup. The inflation
 * factors phi of the variance by reps Monte Carlo draws of msize subjects per group, the RMST and its SE estimated by estimator
 * 0 (Royston-Parmar model, 3 df) or 1 (Kaplan-Meier); every horizon on the same draws. out: nt x 15 row-major (tau, mu0, mu1,
 * Delta, RSDST0, RSDST1, phi0, phi1, n, Monte Carlo SE of n, power, Monte Carlo SE of the power, failed draws, n0, n1).
 * phi_in (nt x 2, may be null): given factors (phi0, phi1 per horizon), no Monte Carlo. best (may be null): index of the horizon
 * with the smallest n (sample size) or the largest power (power), first on ties (t_des of Royston & Parmar 2013).
 * Returns 0, -1, -2, -3 (no difference of the RMSTs at a horizon), -4 (every draw failed). */
int sc_power_rmst(int m, const double* cut, const double* h0, const double* hr, const double* loss, double ratio, double accrual,
                  double followup, int nt, const double* tau, double alpha, int sides, double power, double n, int estimator,
                  int msize, int reps, const double* phi_in, unsigned long long seed, double* out, int* best);

/* ---------------- Separable effects (survcore/separable.hpp) ----------------
 * sc_sep_discrete: cumulative incidence of the event of interest under the four combinations (aY, aD) of the treatment
 * components, discrete time. Fitting rows r = 0..nrow-1 are person-intervals: subject sub[r] (0..nsub-1), interval k[r]
 * (0..nk-1, consecutive from 0 for each subject), indicators c (censored), d (competing event), y (event of interest) at the end
 * of the interval (only the last row of a subject may be non-zero, and rows that stop before interval nk-1 must end with an
 * event or censoring; d and y are ignored where c = 1, y where d = 1). a: treatment
 * of each subject (0/1). Xy, Xd, Xc: nrow x p design rows of the hazards of Y, D, C (with the observed treatment); Xy0/Xy1, Xd0/Xd1,
 * Xc0/Xc1: nsub*nk x p grid rows (subject-major) with the treatment set to 0 and to 1. pc = 0 (Xc* null): no censoring model.
 * Xa: nsub x pa design of the treatment model of methods 2 and 3 (pa = 0, Xa null: randomised treatment, no model; ADR-023).
 * coef_a (pa, may be null). w: frequency weights per subject (null: 1). method: 1 g-formula, 2 weights from the hazard of D, 3 weights from the hazard of Y,
 * 0 all three from one set of fitted hazards.
 * cif: 4 x nk per method (12 x nk for method 0, methods 1, 2, 3 in turn), row 2 aY + aD. coef_y (py), coef_d (pd), coef_c (pc, may
 * be null; NaN when not fitted). iterations[3] (may be null).
 * wmax[3] (may be null): largest weight of methods 1, 2, 3 (Inf if not finite; NaN for method 1 and methods not computed).
 * tsens (may be null; methods 0 and 3 only): 2*nsub*nk values of the sensitivity function t_k(l_k, aY) of Stensrud et al. (2021),
 * sec. 7.3, on the grid (aY = 0 block, then aY = 1); the hazard of Y of the cross combinations of method 3 becomes the hazard of arm aY
 * plus (-1)^aD t (corrected form of eq. (26), ADR-024).
 * -3: rows inconsistent; -4: censored rows but
 * no censoring model (methods 2 and 3); -5: a hazard model without events or without non-events; -6: a treatment arm empty;
 * -7: an adjusted hazard outside [0, 1] on a row at risk of arm aD (the subjects of the cross combination (1 - aD, aD)); -8: no event of
 * interest in an arm (methods 0 and 3). */
int sc_sep_discrete(int nrow, int nsub, int nk, const int* sub, const int* k, const int* y, const int* d, const int* c,
                    const int* a, int py, const double* Xy, const double* Xy0, const double* Xy1, int pd, const double* Xd,
                    const double* Xd0, const double* Xd1, int pc, const double* Xc, const double* Xc0, const double* Xc1,
                    int pa, const double* Xa, const double* w, int method, double* cif, double* coef_y, double* coef_d,
                    double* coef_c, double* coef_a, int* iterations, double* wmax, const double* tsens);

/* sc_sep_boot: the estimates of sc_sep_discrete for nb sets of counts (count: nb x nsub, how often each subject was drawn; the frequency weight
 * of a subject is w times its count). start_* (may be null): starting values, the coefficients of sc_sep_discrete; they change the number of
 * iterations only. cif: nb blocks of the size of sc_sep_discrete, NaN where a sample failed. rcs (nb): 0 or the code of sc_sep_discrete. */
int sc_sep_boot(int nrow, int nsub, int nk, const int* sub, const int* k, const int* y, const int* d, const int* c, const int* a, int py,
                const double* Xy, const double* Xy0, const double* Xy1, int pd, const double* Xd, const double* Xd0, const double* Xd1, int pc,
                const double* Xc, const double* Xc0, const double* Xc1, int pa, const double* Xa, const double* w, int method, const double* tsens,
                const double* start_y, const double* start_d, const double* start_c, const double* start_a, int nb, const int* count, double* cif,
                int* rcs);

/* sc_sep_expand: person-interval rows of sc_sep_discrete from right-censored competing-risks data (layout of Stensrud et al. 2021,
 * Appendix E). Intervals j = 0..nb-2 are (breaks[j], breaks[j+1]] (the first also contains breaks[0]); breaks strictly increasing,
 * finite, breaks[0] >= 0. Subject i (time[i] >= breaks[0], status 0 censored, `cause` the event of interest, any other positive
 * value the competing event) has rows k = 0..j for the interval j that contains time[i], with y, d or c = 1 on the last row, except
 * that a subject censored exactly at the end of interval j was observed through it and is censored in interval j + 1; a
 * subject followed beyond breaks[nb-1] has rows 0..nb-2 with no event (follow-up ends with the last interval). Call with cap = 0 for
 * *nrow, then with arrays of that length (sub 0-based). -2: invalid values (time below breaks[0], status not a whole number >= 0). */
int sc_sep_expand(int n, const double* time, const int* status, int cause, int nb, const double* breaks, int cap, int* sub, int* k,
                  int* y, int* d, int* c, int* nrow);

/* sc_sep_cover: time-varying covariates of the weighted estimators (Stensrud et al. 2021, sec. 7.1). Data rows r = 0..nr-1 in
 * counting-process form (start, stop], grouped by subject id[r] (0-based codes 0..nsub-1, non-decreasing), each subject's rows
 * contiguous (start of a row = stop of the previous one), the first starting at or before breaks[0]. row[i*nk + j] (nk = nb-1) is the
 * row of subject i in force at the start of interval j (start <= breaks[j] < stop), the covariates L_j of that interval; for an
 * interval that starts at or after the last stop of the subject, its last row (not used by the estimators: the subject has left).
 * -3: rows not grouped by subject, not contiguous, or not starting at breaks[0]; -2: a non-finite time or stop <= start. */
int sc_sep_cover(int nr, const int* id, const double* start, const double* stop, int nsub, int nb, const double* breaks, int* row);

/* ---------------- Tests of cumulative incidence curves (survcore/cif_tests.hpp) ---------------- */
/* sc_pepe_mori: two-sample test of Pepe & Mori (1993), sec. 3 and Theorem 1: the cumulative weighted difference of the cumulative
 * incidence (type 0, WP) or of the conditional probability P_R / (1 - P_D) (type 1, WCP) of `cause` on [0, tau], all other
 * positive status values pooled as the competing event. group 0/1, status 0 = censored. tau NaN: the smaller of the two largest
 * observation times. weight 0: Pepe & Mori (Kaplan-Meier of the censoring time); 1: Pintilie (2006), censoring and competing events
 * together; 2: W = 1. out[7] = statistic, its variance, z, chi-square z^2 (1 df), two-sided normal p-value, tau used, the unscaled
 * integral.
 * -3: tau beyond the smaller of the two largest observation times; -4: a group is empty; -5: the variance cannot be computed (a
 * term with fewer than two at risk, 1 - P_D = 0 for type 1, or a variance that is not positive). */
int sc_pepe_mori(int n, const double* time, const int* status, const int* group, int cause, double tau, int weight, int type,
                 double* out);

/* sc_fixed_time_chisq: Klein & Moeschberger (2003), sec. 7.8, eq. (7.8.5): equality of K independent estimates theta (survival or
 * cumulative incidence at a fixed time) with variances v; out[3] = chi-square, df (K - 1), upper-tail p-value.
 * -2: a non-finite estimate or a variance that is not positive. */
int sc_fixed_time_chisq(int K, const double* theta, const double* v, double* out);

/* Group-sequential designs (R8b, stage S5; docs/R8B_POWER_DESIGN.md section 7). Z_1..Z_K have the canonical joint distribution with
 * information info[0..k-1] (increasing), Z_k ~ N(theta sqrt(info[k]), 1) (Jennison & Turnbull 2025, eq. 3.1). r: grid parameter of
 * J&T sec. 31.2 (6 <= r <= 64; 18 gives errors below 1e-8). Infinite limits are allowed in a and b.
 * sc_gs_spend: cumulative spending f(t[j]) of total alpha (one tail): family 0 Lan-DeMets O'Brien-Fleming type, 1 Lan-DeMets Pocock type,
 * 2 Hwang-Shih-DeCani (par = gamma), 3 Kim-DeMets (par = rho > 0); t in [0, 1]. */
int sc_gs_spend(int family, double par, double alpha, int k, const double* t, double* out);
/* sc_gs_probs: probabilities up[j], lo[j], inner[j] of leaving the continuation region (a[j], b[j]) at analysis j upwards, downwards or
 * (when ia, ib are not null and finite at j: continuation region (a, ia) and (ib, b)) into the inner interval (ia, ib) (J&T sec. 31.2). */
int sc_gs_probs(int k, const double* info, const double* a, const double* b, const double* ia, const double* ib, double theta, int r,
                double* up, double* lo, double* inner);
/* sc_gs_bounds_spend: upper boundaries b[j] from cumulative one-tail spending cum_spend[j] (non-decreasing; an increment below 1 - Phi(8) gives the boundary 8, as in gsDesign and rpact); mode 0 one-sided
 * (a = -Inf), mode 1 symmetric two-sided (a = -b, cum_spend per tail) (J&T sec. 31.4.1). */
int sc_gs_bounds_spend(int k, const double* info, int mode, const double* cum_spend, int r, double* b, double* a);
/* sc_gs_bounds_const: boundaries b[j] = c shape[j] (free[j] = 1) or shape[j] (free[j] = 0) with c such that the one-tail type I error
 * is alpha_tail (J&T sec. 31.3.2); out_c = c. mode as above. */
int sc_gs_bounds_const(int k, const double* info, int mode, const double* shape, const int* free_k, double alpha_tail, int r, double* b,
                       double* a, double* out_c);
/* Stage S6 (futility, inner wedge). sc_gs_bounds_beta: boundaries b[j], a[j] from cumulative Type I error cum_alpha[j] spent under
 * theta = 0 and cumulative Type II error cum_beta[j] spent under theta (> 0), both non-decreasing, the last cum_alpha = the total
 * (J&T 2025 sec. 8.3-8.4, 8.2.5, 31.4.1). mode 0 binding futility (one-sided), 1 non-binding futility (b from the Type I error with no
 * lower boundary), 2 inner wedge (cum_alpha in both tails, a[j] >= 0 is a limit for |Z_j|). The last analysis gets a = b; an earlier analysis
 * with a >= b ends the test: *kend = number of analyses used, the later entries are NaN. */
int sc_gs_bounds_beta(int k, const double* info, int mode, double theta, const double* cum_alpha, const double* cum_beta, int r, double* b,
                      double* a, int* kend);
/* sc_gs_imax: maximum information I_max for I_j = frac[j] I_max (frac increasing, last 1) with a[K] = b[K] (modes 0 to 2 as above) or, mode 3,
 * the I_max of a one-sided test with no early stopping to accept H0 and power 1 - cum_beta[K-1] at theta (J&T sec. 5.3, eq. 8.17-8.18);
 * out_info = I_max. Returns -3 when I_max is not bracketed (it is not below the fixed-sample information). */
int sc_gs_imax(int k, const double* frac, int mode, double theta, const double* cum_alpha, const double* cum_beta, int r, double* out_info);

/* sc_gs_imax_fixed: maximum information I_max and the boundaries b[j] of a fixed boundary family (b[j] = c shape[j] for free_k[j] = 1, shape[j]
 * otherwise; one-tail type I error alpha_tail; mode 0 one-sided, 1 two-sided symmetric) for I_j = frac[j] I_max with power 1 - beta at theta
 * (J&T sec. 2.7.1, 5.3, 31.3.2); out_info = I_max. Returns -3 when I_max is not bracketed. */
int sc_gs_imax_fixed(int k, const double* frac, int mode, double theta, const double* shape, const int* free_k, double alpha_tail, double beta,
                     int r, double* out_info, double* b);
/* Stage S7 (survival layer; docs/R8B_POWER_DESIGN.md sec. 7.4). sc_gs_info_events: information of the log-rank statistic from the events
 * (to_info = 1, I = d q (1 - q), Schoenfeld 1983 eq. (1); J&T 2025 sec. 17.2) or the events from the information (to_info = 0); q = share of
 * the experimental group. sc_gs_survival: expected events by calendar time for n_total subjects entering uniformly over [0, a] and followed
 * to a + f, one cause with piecewise-constant control hazards haz[j] on [cut[j], cut[j + 1]), loss hazards loss[j] (null: none), the
 * experimental hazards hr times the control ones, share q, integ as sc_power_event_prob. mode 0: x = planned events at the looks (increasing)
 * -> calendar times out_times, expected events out_events (= x) and enrolled subjects out_enrolled; mode 1: x = calendar times -> events;
 * mode 2: as mode 0 with n_total = x[k - 1] / (probability of an event by a + f), returned in out_n (n_total ignored). Code -3: the events
 * are not reached by a + f. sc_gs_expected: probabilities out_pstop[j] of stopping at analysis j (the continuation region and the stopping
 * rule as sc_gs_probs) and the expectations out_exp[i] = sum_j out_pstop[j] qty[i * k + j] of nq quantities planned at the analyses
 * (events, subjects, calendar time). sc_gs_scales: p-value 1 - Phi(z) and hazard-ratio limit null_hr exp(-z / sqrt(info)) of the
 * boundaries z (null_log_hr = log of the null hazard ratio, 0 or the log of the non-inferiority margin). */
int sc_gs_info_events(int k, const double* x, double q, int to_info, double* out);
int sc_gs_survival(int mode, int k, const double* x, int m, const double* cut, const double* haz, const double* loss, double hr, double q,
                   double a, double f, int integ, double n_total, double* out_events, double* out_times, double* out_enrolled,
                   double* out_n);
int sc_gs_expected(int k, const double* info, const double* a, const double* b, const double* ia, const double* ib, double theta, int r,
                   int nq, const double* qty, double* out_exp, double* out_pstop);
int sc_gs_scales(int k, const double* info, const double* z, double null_log_hr, double* out_p, double* out_hr);

/* Stage S8 (analysis of a running trial; docs/R8B_POWER_DESIGN.md section 7). Reference test: fixed sample, rejects at the final information
 * info_final when Z >= crit (sides 1) or |Z| >= crit (sides 2). sc_gs_condpower: at the interim information info_k[i] <= info_final with
 * statistic z[i], kind 0 conditional power at the drift theta[i] (J&T 2025, eq. 11.3 and its two-sided form), kind 1 predictive power with a
 * flat prior (eq. 11.7-11.9, 11.12; theta ignored, may be null). sc_gs_curtail: the Z value at which the power (kind as above, at theta) equals
 * gamma (0.5 < gamma < 1): accept 0 stop to reject (eq. 11.4, 11.10, two-sided 11.12), accept 1 stop to accept H0, power <= 1 - gamma (eq. 11.5,
 * 11.11; one-sided only). Code -3: a combination not offered (two-sided accept, or two-sided conditional with theta != 0). */
int sc_gs_condpower(int n, const double* info_k, const double* z, double info_final, double crit, int sides, int kind,
                    const double* theta, double* out);
int sc_gs_curtail(int n, const double* info_k, double info_final, double crit, int sides, int kind, int accept, double theta, double gamma,
                  double* out);

/* sc_gs_stagewise: analysis on stopping at analysis t (1-based count of analyses used) with statistic z (J&T 2025, sec. 9.4-9.6, stage-wise
 * ordering, interval continuation regions (a[j], b[j]) of the t analyses, information info[j] increasing). out[7]: one-sided upper and lower
 * p-values at theta = 0, two-sided p-value (twice the smaller, at most 1), maximum likelihood estimate z / sqrt(info[t-1]), median unbiased
 * estimate, and the equal-tailed confidence interval of coverage level (eq. 9.14). */
int sc_gs_stagewise(int t, const double* info, const double* a, const double* b, double z, double level, int r, double* out);

/* sc_gs_rci: repeated confidence intervals (J&T 2025, ch. 10). Parent test: two-sided, Type I error alpha (< 0.5 here), kind 0 spending
 * (family and par as sc_gs_spend, frac[i] the planned information fraction of analysis i), kind 1 fixed family (shape, free_k as
 * sc_gs_bounds_const); the j analyses with information info[i] (kind 1 needs all planned analyses, the constant of the family depends on them). out[2]: the critical
 * value c_at(alpha) of analysis at (1-based, at <= j; the RCI is (z -+ c) / sqrt(info[at-1]), eq. 10.5) and the repeated p-value of z at analysis at (sec. 10.4; 1e-12 or 0.99 at the ends of the search). */
int sc_gs_rci(int j, int at, const double* info, int kind, int family, double par, const double* frac, const double* shape, const int* free_k,
              double alpha, double z, int r, double* out);

/* Stage S9 (adaptive designs; docs/R8B_POWER_DESIGN.md section 8; Wassmer and Brannath 2016, ch. 6). sc_ad_levels: levels of a two-stage
 * combination test (test 0 weighted Fisher product test with exponent w > 0, test 1 weighted inverse normal test with first-stage weight w
 * in (0, 1), test 2 circular conditional error function, mode 1 only); stop with rejection if p1 <= alpha1, retain if p1 > alpha0. mode 0:
 * alpha1 = par given; mode 1: critical value of the test without early rejection at level alpha, alpha1 from the level condition; mode 2:
 * alpha1 = alpha2 (Pocock type). out: alpha1, critical value (Fisher: product scale; others: z scale), second-stage local level alpha2.
 * Code -3: no design with these arguments. sc_ad_cef: conditional error function A(p1) at n p-values. sc_ad_crp_gs: conditional rejection
 * probability (out[0] upper, out[1] lower boundary crossed later) of the group-sequential design (info, a, b) given z at analysis `at`
 * (1-based, at < k) under the drift theta; r the grid parameter of sc_gs_probs. */
int sc_ad_levels(int test, int mode, double alpha, double alpha0, double par, double w, int r, double* out);

/* Slice 4: Fisher's product test with K <= 6 stages (W&B sec. 6.5, eq. (6.19)). sc_ad_fisher_k: thresholds c[0..K-1] on the product of the
 * stage-wise p-values and stage-wise errors P[0..K-1] at level alpha; retention levels a0[0..K-2] (1 = none); mode 0 user cumulative
 * spending par[0..K-1] (par[K-1] = alpha), mode 1 equal local levels (equalAlpha), mode 2 full level at the last stage (fullAlpha).
 * Code -3: no design. sc_ad_fisher_p: stage-wise errors P[0..K-1] for given thresholds c. */
int sc_ad_fisher_k(int K, int mode, double alpha, const double* a0, const double* par, double* c, double* P);
int sc_ad_fisher_p(int K, const double* c, const double* a0, double* P);
int sc_ad_cef(int test, int n, const double* p1, double alpha1, double alpha0, double crit, double w, double* out);
int sc_ad_crp_gs(int k, const double* info, const double* a, const double* b, int at, double z, double theta, int r, double* out);

/* S9 slice 2 (Wassmer and Brannath 2016, ch. 7). sc_ad_condpower: conditional power CP = 1 - Phi(Phi^-1(1 - a) - theta sqrt(info2)) (eq. 7.2) for
 * the conditional error values a[i] = A(p1) (1 = already rejected, 0 = stopped), drifts theta[i] and second-stage information info2[i]; n values.
 * sc_ad_reassess: second-stage information for the target conditional power cp in (0, 1) at theta[i] (eq. 7.4), bounded by [imin, imax]
 * (eq. 7.6), NaN where a[i] is not in (0, 1); `achieved` is the conditional power at the returned information. sc_ad_cef_inv: for the
 * conditional power thresholds cp0[i] in (0, 1) at theta[i] and information info2[i] (sec. 7.2) the conditional error aval[i] = A(p1) and the
 * first-stage p-value out[i] with that conditional error in the continuation region (not clipped to (alpha1, alpha0]; NaN where the
 * conditional error function of the design has none, as for the circular function above 1/2). */
int sc_ad_condpower(int n, const double* a, const double* theta, const double* info2, double* out);
int sc_ad_reassess(int n, const double* a, const double* theta, double cp, double imin, double imax, double* info, double* achieved);
int sc_ad_cef_inv(int test, int n, const double* cp0, const double* theta, const double* info2, double alpha1, double alpha0, double crit, double w,
                  double* aval, double* out);


/* S9 slice 3 (Wassmer and Brannath 2016, ch. 8). sc_ad_pvalue: overall p-value of the stage-wise ordering (eq. (8.1)-(8.2); qstage = p1 when the first
 * stage stops the trial, NaN when it continues and p2[i] is NaN) and repeated p-values (qrep1 for the first stage, qrep2 for both stages, eq. (8.3)-(8.5))
 * of the combination test (test 0 weighted Fisher with exponent w, test 1 inverse normal with first-stage weight w) with levels alpha1 (0 = no early
 * rejection) and alpha0 (1 = no futility) of the design at level alpha. sc_ad_bound: exact (stage-wise ordering) and repeated lower confidence bounds
 * of the effect at confidence level 1 - gamma from the stage-wise estimates and standard errors (est2, se2 both NaN: no second stage). sc_ad_estimates:
 * overall ML, fixed weighted (weight rho of the first stage) and adaptively weighted (eq. (8.14), weights w1, sqrt(1 - w1^2)) estimates. Code -2: arguments
 * out of range. */
int sc_ad_pvalue(int test, double alpha, double alpha1, double alpha0, double w, int r, int n, const double* p1, const double* p2,
                 double* qstage, double* qrep1, double* qrep2);
int sc_ad_bound(int test, double alpha, double alpha1, double alpha0, double w, int r, double gamma, int n, const double* est1, const double* se1,
                const double* est2, const double* se2, double* lexact, double* lrep1, double* lrep2);
int sc_ad_estimates(int n, const double* est1, const double* se1, const double* est2, const double* se2, double w1, double rho, double* ml,
                    double* fixed, double* adapt);

/* S9 slice 5 (Wassmer and Brannath 2016, ch. 9). sc_ad_surv: from K cumulative one-sided log-rank statistics lr (positive favours the experimental
 * arm), cumulative events d (increasing) and allocation ratios r: independent-increment statistics z and p-values (eq. (9.1)), inverse normal statistic
 * zin of the first k stages (eq. (9.2); weights w, or from the planned cumulative events dplan by eq. (9.3): exactly one of w and dplan), hazard ratio
 * estimate hr (eq. (9.5)), stage-wise estimate est and standard error se of minus the log hazard ratio, and the repeated confidence interval
 * [lo, hi] of the hazard ratio for the critical values crit (eq. (9.7); NaN gives NaN). Code -2: arguments out of range. */
int sc_ad_surv(int K, const double* lr, const double* d, const double* r, const double* w, const double* dplan, const double* crit, double* z, double* p,
               double* zin, double* hr, double* est, double* se, double* lo, double* hi);


/* ---------------- Version and error text ---------------- */
const char* sc_version(void);
int sc_abi_version(void);
/* Stable text for a return code (0, -1, -2, -3, -4, -9). */
/* Stage SIM1 (survcore/simulate.hpp): generation of survival and competing-risks data from cause-specific parametric hazards
 * (Beyersmann, Latouche, Buchholz & Schumacher 2009, Stat Med 28:956-971, sec. 3.2). sc_sim_cs: n subjects, K causes plus (has_cens = 1)
 * an independent censoring model, specifications packed as K + has_cens entries (the last one the censoring model): dist (ParDist
 * code: 0 exponential, 1 Weibull, 2 Gompertz, 3 log-normal, 4 log-logistic, 5 generalised gamma, 6 Royston-Parmar, 7 piecewise
 * exponential), aft (0 PH, 1 AFT), p (covariates of the entry), xoff (first covariate column of the entry in X), nknots and the
 * concatenated knots (RP and PWEXP only), theta the concatenated parameters of each entry on the estimation scale of parsurv (location
 * u0, p coefficients, shape parameters). X is n x ldx row-major (ldx may be 0). tau: administrative censoring time (infinity: none).
 * seed: used when no index source is installed (ADR-008). Output: time, cause (0 censored, k + 1), tlat (event time before censoring;
 * infinity when the subject never fails), clat (censoring time before the administrative cut). Returns 0, -1, -2.
 * sc_sim_cs_truth: for nx covariate rows of X (nx x ldx) the cumulative incidence of each cause at the m increasing times (cif, nx x m x K
 * row-major), the survival function (surv, nx x m) and the restricted mean survival time up to tau (rmst, nx); tmax bounds the quadrature.
 * In every sc_sim_*_truth function tau = 0 means that the restricted mean is not wanted: it is not computed and rmst is set to zero (used
 * for the average of the truth over many covariate rows). */
/* Covariates that change at stated times: one interval (a, b] of follow-up with the covariate rows X of the interval (n x ldx).
 * sc_sim_piece: for every row, given no event up to a, the event time in (a, b] and its cause (time = infinity, cause = 0: none).
 * sc_sim_piece_truth: given no event up to a, the probability of each cause in the interval (dF, n x K), of surviving it (surv) and the
 * mean time event-free in it (rm); b finite. Models and codes as sc_sim_cs. Return 0, -1, -2. */
int sc_sim_piece(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                 const double* theta, const double* X, double a, double b, unsigned long long seed, double* time, int* cause);
int sc_sim_piece_truth(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                       const double* theta, const double* X, double a, double b, double* dF, double* surv, double* rm);
/* Simulated trials (survcore/simulate_trial.hpp). sc_trial_accrual: entry times with a rate constant between cut[0] = 0 < ... < cut[m].
 * sc_sim_switch: events with switching between two arms; X0 rows with the assigned arm, X1 with the other, rate the switching hazard of
 * each row; time infinity and cause 0 when the subject never fails, sw the time of switching (infinity: none). sc_sim_switch_truth:
 * cif (nx x m x K), surv (nx x m) and rmst (nx; restricted mean up to tau_r) under switching (intention to treat); times increasing. sc_trial_looks: calendar time, counted
 * events, subjects entered and whether the target was reached for nev looks at event numbers or ncal looks at calendar times; counted
 * flags the events that count. sc_trial_cut: time and status as observed at calendar time c (time NaN: not yet entered). Models and
 * codes as sc_sim_cs. Return 0, -1, -2. */
/* sc_sim_curves: draws from predicted curves (survcore/simulate_curves.hpp); cif[(i m + j) K + k] the incidences at the increasing
 * times, step != 0 for step curves; a draw beyond the last time is censored there (cause 0). Returns 0, -1, -2. */
int sc_sim_curves(int n, int m, int K, const double* times, const double* cif, int step, unsigned long long seed, double* time, int* cause);
/* sc_sim_performance: performance measures of a simulation study (survcore/simulate_study.hpp, out[27]); sc_sim_seeds: the seeds of
 * the replicates. Return 0, -1, -2. */
int sc_sim_performance(int n, const double* estimate, const double* se, const double* lower, const double* upper, const double* p,
                       const double* truth, double null_value, double level, double alpha, double* out);
int sc_sim_seeds(int n, unsigned long long seed, int* out);
/* sc_seed_stream: the seed of stream k >= 0 of a call with seed 'seed' (survcore/simulate_study.hpp, ADR-038). Returns 0, -1 (out),
 * -2 (k < 0). */
int sc_seed_stream(int seed, int k, int* out);
/* sc_sim_pwx, sc_sim_pwx_truth: piecewise constant cause-specific hazards that differ by row, rate[(i J + j) K + k] on
 * (grid[j-1], grid[j]] (survcore/simulate_curves.hpp). Return 0, -1, -2 (grid, rate or time out of range). */
int sc_sim_pwx(int n, int J, int K, const double* grid, const double* rate, unsigned long long seed, double* time, int* cause);
int sc_sim_pwx_truth(int n, int J, int K, const double* grid, const double* rate, int m, const double* times, double tau, double* cif,
                     double* surv, double* rmst);
int sc_trial_accrual(int n, int m, const double* cut, const double* rate, unsigned long long seed, double* entry);
int sc_sim_switch(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X0, const double* X1, const double* rate, unsigned long long seed, double* time, int* cause, double* sw);
int sc_sim_switch_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                        const double* theta, const double* X0, const double* X1, const double* rate, int m, const double* times, double tmax, double tau_r,
                        double* cif, double* surv, double* rmst);
int sc_trial_looks(int n, const double* entry, const double* time, const int* counted, int nev, const double* events_target, int ncal,
                   const double* calendar, double end, double* when, int* events, int* enrolled, int* reached);
int sc_trial_cut(int n, const double* entry, const double* time, const int* status, double c, double* time_out, int* status_out);
int sc_sim_cs(int n, int K, int has_cens, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
              const double* theta, const double* X, double tau, unsigned long long seed, double* time, int* cause, double* tlat, double* clat);
/* The scale code aft of the specifications of sc_sim_cs: aft (0 PH, 1 AFT) + 2 (shift columns of the shape parameters) + 4 link, link 1
 * proportional odds, 2 additive hazards (PH parametrisation of the baseline, causes only). sc_sim_additive_check: bad_row (1-based, 0 none) and
 * bad_cause (1-based) of the first row of X whose additive hazard h0(t) + beta'x would be negative; to be called before a generator or a truth
 * routine that has an additive cause. Return 0, -1, -2. */
int sc_sim_additive_check(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                          const double* theta, const double* X, int* bad_row, int* bad_cause);
int sc_sim_cs_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                    const double* theta, const double* X, int m, const double* times, double tmax, double tau, double* cif, double* surv, double* rmst);
/* sc_sim_tt (stage SIM3, slice 1): competing-risks data whose cause-specific hazards have time-varying effects,
 * h_k(t | x) = h_k0(t | x) exp{ sum_{terms j of cause k} tcoef[j] W[, j] g_j(t) }, g_j(t) = t (ttype 0), log t (1) or I(t > tcut[j]) (2). A tabulated g(t)
 * is a run of terms of one cause and one column of W: ttype 3 (first node) then 4 (each following node, increasing tcut), the value of the node
 * in tcoef; linear in t between the nodes, constant outside.
 * The baseline models are packed as in sc_sim_cs (no censoring model); W: n x nt row-major, the covariate value of each term; tcause: 0-based.
 * Output as sc_sim_cs. Returns -3 when the cumulative hazard of a subject is infinite at every positive time. sc_sim_tt_truth: as
 * sc_sim_cs_truth for nx rows of X and of W (nx x nt). */
int sc_sim_tt(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
              const double* theta, const double* X, int nt, const int* tcause, const int* ttype, const double* tcut, const double* tcoef, const double* W,
              double tau, unsigned long long seed, double* time, int* cause, double* tlat, double* clat);
int sc_sim_tt_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                    const double* theta, const double* X, int nt, const int* tcause, const int* ttype, const double* tcut, const double* tcoef,
                    const double* W, int m, const double* times, double tau, double* cif, double* surv, double* rmst);
/* sc_sim_sd: data with a proportional subdistribution hazard for cause 1 (Fine & Gray 1999, sec. 6; Beyersmann, Allignol & Schumacher 2012,
 * sec. 5.3.6): F_1(t | x) = 1 - (1 - p0 G(t))^{exp(beta'x)}, p0 in (0, 1) the baseline plateau, beta the pb coefficients on columns jb .. jb + pb - 1
 * of X (n x ldx row-major). Specifications packed as in sc_sim_cs, 2 + has_cens entries: 0 = G (proper distribution, no covariates), 1 = the
 * competing cause (its own covariates and parameters), 2 = independent censoring. Output as sc_sim_cs (cause 1, 2, 0 censored). sc_sim_sd_truth:
 * cif (nx x m x 2), surv (nx x m) and restricted mean up to tau. Return 0, -1, -2. */
int sc_sim_sd(int n, int has_cens, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
              const int* nknots, const double* knots, const double* theta, const double* X, double tau, unsigned long long seed, const double* u1, double* time, int* cause,
              double* tlat, double* clat);
int sc_sim_sd_truth(int nx, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                    const int* nknots, const double* knots, const double* theta, const double* X, int m, const double* times, double tau,
                    double* cif, double* surv, double* rmst);
/* sc_sim_dcif: data from a model of the cumulative incidence, directcif joint (constrained = 0, K causes, Jeong & Fine 2006, 2007) or constrained
 * (constrained = 1, K = 2, Shi, Cheng & Jeong 2013; family 0 logistic, 1 Weibull, 2 log-logistic, 3 log-normal for the time distribution of the
 * competing cause, nw covariates W of its location and nv covariates V of its shape, all columns used). The model is the one of
 * sc_directcif_predict2 / sc_constrainedK_predict_cov: p covariates X, alpha_free / alpha_value, baseline and knots as there, theta the whole
 * parameter vector on the estimation scale (constrained: then a_2, b_2, the nw coefficients eta, the nv coefficients zeta). Cause k with
 * probability F_k(inf | x), no event with the rest; the time from F_k(t | x) / F_k(inf | x) (Larson & Dinse 1985). Independent censoring from a
 * parametric model (cdist, caft, pc covariates Xc, cknots, ctheta as one specification of sc_sim_cs) and administrative censoring at tau.
 * Output: time, cause (0 censored or never fails, k), tlat (infinity when no event), clat. bad_row: 1-based first row with sum_k F_k(inf) above one
 * (return -2), else 0. sc_sim_dcif_truth: cif (nx x m x K), plateau (nx x K), surv (nx x m), rmst up to tau. Return 0, -1, -2. */
int sc_sim_dcif(int n, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V,
                int has_cens, int pc, int cdist, int caft, int cnknots, const double* cknots, const double* ctheta, const double* Xc,
                double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row);
int sc_sim_dcif_truth(int nx, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                      const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V,
                      int m, const double* times, double tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row);

/* sc_sim_censor: n censoring times of one mechanism independent of the event (Beyersmann, Allignol & Schumacher 2012, sec. 2.1.3, 5.1). kind = 0: one
 * parametric specification (dist, aft, p, xoff, nknots, knots, theta as one entry of sc_sim_cs; covariates X, n x ldx row-major); kind = 1: uniform on
 * (a, b), 0 <= a < b. cin (n values or NULL): the earliest censoring time of earlier mechanisms; out = min(cin, draw). Returns 0, -1 (null pointer, bad size) or
 * -2 (invalid specification or non-finite covariate).
 * sc_sim_apply_censor: observation under the censoring times cx (positive, may be +infinity): time and cause (0 = censored) are replaced where cx < time, clat
 * becomes min(clat, cx). Returns 0, -1 or -2 (cx not positive or NaN). */
/* Subdistribution scale with time-varying effects on the subdistribution hazard of cause 1 (terms as in sc_sim_tt, all of cause 1;
 * no censoring model, tau is administrative). -3: a subdistribution hazard that cannot be integrated at zero. */
int sc_sim_sd_tt(int n, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                 const int* nknots, const double* knots, const double* theta, const double* X, int nt, const int* ttype, const double* tcut,
                 const double* tcoef, const double* W, double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat);
int sc_sim_sd_tt_truth(int nx, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                       const int* nknots, const double* knots, const double* theta, const double* X, int nt, const int* ttype, const double* tcut,
                       const double* tcoef, const double* W, int m, const double* times, double tau, double* cif, double* surv, double* rmst);
/* Joint model of the cumulative incidence with time-varying effects of the spline baselines: TV n x ntv, tvuse (sum_k nbase_k) x ntv
 * flags (never the intercept gamma_0). With several causes of which one has a spline baseline the model is used up to a finite horizon
 * (tau of the generation; `horizon` of the truth). -2 with bad_row > 0: incidences adding up to more than 1; -3 with bad_row: the
 * spline of that row does not increase; -4: a finite horizon is needed (or a time of the truth is beyond it). */
int sc_sim_dcif_tvc(int n, int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                    const double* knots, const double* theta, const double* X, int ntv, const double* TV, const int* tvuse,
                    int has_cens, int pc, int cdist, int caft, int cnknots, const double* cknots, const double* ctheta, const double* Xc,
                    double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row);
int sc_sim_dcif_tvc_truth(int nx, int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                          const double* knots, const double* theta, const double* X, int ntv, const double* TV, const int* tvuse, double horizon,
                          int m, const double* times, double tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row);
int sc_sim_censor(int n, int kind, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X, double a, double b, unsigned long long seed, const double* cin, double* out);
int sc_sim_apply_censor(int n, const double* cx, double* time, int* cause, double* clat);

/* sc_sim_interval: interval-censored observation of n event times by examination times independent of the event (Zeng, Mao & Lin 2016, sec. 2;
 * Mao, Lin & Zeng 2017, sec. 2): schedule visits (m increasing positive times), each shifted by a normal error of sd `jitter` and missed with
 * probability `miss`; follow-up ends at min(clat, tau). tlat: event times (+infinity: never); cause: cause observed by the end of follow-up
 * (0: none). Output: (left, right] (right = +infinity: not detected, status 0), status the cause, nexam the examinations attended.
 * Returns 0, -1 (null pointer, bad size) or -2 (visits not increasing positive finite, miss outside [0, 1), jitter negative, tau or a time invalid). */
int sc_sim_interval(int n, int m, const double* visits, double miss, double jitter, double tau, const double* tlat, const double* clat,
                    const int* cause, unsigned long long seed, double* left, double* right, int* status, int* nexam);

/* sc_sim_binary_logit (stage SIM3, slice 4): n binary values with P(1) = expit(g0 + gamma'z), a treatment assigned by a logistic model of the
 * covariates (Robins, Hernan & Brumback 2000). Z: n x q row-major (NULL and gamma NULL when q = 0). Returns 0, -1 (null pointer, bad size) or
 * -2 (a value not finite). */
int sc_sim_binary_logit(int n, int q, const double* Z, double g0, const double* gamma, unsigned long long seed, double* out);

/* sc_sim_normal_linear (stage SIM3, slice 4): n values g0 + gamma'z + sd e, e standard normal; one measurement of a continuous time-varying
 * covariate (a conditional density of Stensrud et al. 2021, eq. (19)). Arguments as sc_sim_binary_logit. Returns 0, -1 (null pointer, bad
 * size) or -2 (a value not finite, sd negative). */
int sc_sim_normal_linear(int n, int q, const double* Z, double g0, const double* gamma, double sd, unsigned long long seed, double* out);

/* sc_sim_discrete (stage SIM3, slice 4): competing events in discrete time with logistic hazards (Stensrud et al. 2020, sec. 6.2; Stensrud et al.
 * 2021, Appendix E: the competing event precedes the event of interest within an interval). Intervals (breaks[j], breaks[j+1]], j < nk, breaks[0] = 0.
 * logit h_c(j | x) = alpha[c nk + j] + sum_l x_l B[l nk + j]; c = 0: event of interest (cause 1, columns 0..p1-1), c = 1: competing event
 * (cause 2, columns p1..p-1). X: n x p, B: p x nk, row-major. time: end of the interval of the event, else min(tau, breaks[nk]) with cause 0.
 * Returns 0, -1 (null pointer, bad size) or -2 (breaks not increasing from 0, a value not finite, tau not positive). */
int sc_sim_discrete(int n, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B, double tau,
                    unsigned long long seed, double* time, int* cause, double* tlat, double* clat);

/* sc_sim_discrete_truth: for nx covariate rows the cumulative incidence of both causes (cif[(i mt + m) 2 + c]), the survival function
 * (surv[i mt + m]) at the times and the restricted mean up to tau (Stensrud et al. 2020, eq. (10)). Same returns as sc_sim_discrete. */
int sc_sim_discrete_truth(int nx, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B, int mt,
                          const double* times, double tau, double* cif, double* surv, double* rmst);

/* sc_sim_sep_cs (stage SIM3, slice 4): cumulative incidence of cause `j` (0-based) under the four combinations of the treatment components, in
 * continuous time (Martinussen & Stensrud 2020, sec. 2.4), averaged with the weights w over nx covariate rows. Model arguments as sc_sim_cs_truth;
 * X0, X1 (nx x ldx): design rows with the treatment at its first and second value. The other causes form the competing event and receive a_D.
 * out[(2 a_Y + a_D) m + i] at times[i] (increasing). Returns 0, -1 (null pointer, bad size) or -2 (specification, design, weights or times invalid). */
int sc_sim_sep_cs(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X0, const double* X1, const double* w, int j, int m, const double* times, double tmax, double* out);

/* sc_sim_cov: n x p covariates (out, row-major), marginals type[j] = 0 normal(a, b = sd), 1 binary(a = P(1)), 2 categorical (nlev[j] levels coded
 * 1..L, their probabilities in prob, concatenated over the categorical variables in order), 3 uniform(a, b); R (p x p, row-major, NULL = independent) is the
 * correlation matrix of the Gaussian copula (unit diagonal, symmetric, positive definite; extension, project rule 10(c)). Returns 0, -1 (null pointer, bad size) or
 * -2 (parameter out of range, R not a correlation matrix). */
int sc_sim_cov(int n, int p, const int* type, const double* a, const double* b, const int* nlev, const double* prob, const double* R,
               unsigned long long seed, double* out);

/* sc_sim_frailty (stage SIM2, slice 4): n x m log multiplicative frailties (out, row-major), every column of mean one and variance `variance` on the
 * frailty scale, dist 0 gamma (Clayton 1978; Hougaard 2000), dist 1 log-normal (log z ~ N(-s2/2, s2), s2 = log(1 + variance); Balan & Putter 2020);
 * R (m x m, row-major, NULL = independent) is the correlation matrix of the Gaussian copula between the columns (unit diagonal, symmetric, positive
 * definite; extension, project rule 10(c)). Returns 0, -1 (null pointer, bad size) or -2 (dist, variance or R out of range). */
int sc_sim_frailty(int n, int m, int dist, double variance, const double* R, unsigned long long seed, double* out);
/* sc_sim_cluster_uniform: n uniform numbers U = 1 - psi(E / z), E ~ Exp(1), psi the Laplace transform of the gamma distribution of mean 1 and
 * the given variance, logz the log cluster effects (sc_sim_frailty, dist 0, same variance): the argument u1 of sc_sim_sd, sc_sim_sd_tt, sc_sim_dcif
 * and sc_sim_dcif_tvc, which replaces their uniform number of cause 1 and keeps the marginal cumulative incidence (Scheike et al. 2010, eq. (1)).
 * u1 = NULL there means independent subjects. Return 0, -1, -2. */
int sc_sim_cluster_uniform(int n, double variance, const double* logz, unsigned long long seed, double* out);

/* sc_sim_cure (stage SIM2, slice 5): data from a cure model, cured fraction pi = expit(g0 + Z gamma) (Z: n x pz row-major, no intercept), mixture = 1
 * (S = pi + (1 - pi) S_u; Boag 1949, Berkson & Gage 1952, Farewell 1982) or 0 (promotion time, S = pi^{F_u}; Yakovlev & Tsodikov 1996, Chen, Ibrahim & Sinha 1999).
 * One latency specification packed as one entry of sc_sim_cs (dist, aft, p, xoff, nknots, knots, theta; covariates X, n x ldx row-major). tau: administrative
 * censoring time (infinity: none). Output as sc_sim_cs: time, cause (1 event, 0 censored), tlat (infinity for a cured subject), clat (infinity).
 * sc_sim_cure_truth: for nx rows (X nx x ldx, Z nx x pz) the cured fraction (pi), the survival function at the m increasing times (surv, nx x m) and the
 * restricted mean up to tau (rmst). Returns 0, -1 (null pointer, bad size) or -2 (invalid specification, non-finite value). */
int sc_sim_cure(int n, int mixture, int ldx, int pz, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                const double* theta, const double* X, const double* Z, double g0, const double* gamma, double tau, unsigned long long seed,
                double* time, int* cause, double* tlat, double* clat);
int sc_sim_cure_truth(int nx, int mixture, int ldx, int pz, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                      const double* theta, const double* X, const double* Z, double g0, const double* gamma, int m, const double* times, double tau,
                      double* pi, double* surv, double* rmst);

/* sc_sim_calib (stage SIM2, slice 5b): one step of the calibration of simulated data. n subjects with the time under the fixed censoring and the cause
 * (0 censored, 1..K). The mechanism to solve: kind 0 one parametric specification (as one entry of sc_sim_cs; X n x ldx) whose hazard is multiplied by
 * lambda, kind 1 uniform on (a, a + (b - a)/lambda), kind -1 none. target: wanted P(censored) (negative: not targeted, lambda = 1); shares: K positive
 * values or NULL. Output: lambda, prob (K + 1: censored, causes), step (K: increment of the log hazard multiplier of each cause, step[0] = 0), min_cens
 * and max_cens (attainable range). Returns 0, 1 (target not attainable; min_cens, max_cens set), 2 (a cause without observed events), -1, -2. */
int sc_sim_calib(int n, int K, const double* time, const int* cause, int kind, int ldx, const int* dist, const int* aft, const int* p, const int* xoff,
                 const int* nknots, const double* knots, const double* theta, const double* X, double a, double b, double target, const double* shares,
                 double* lambda, double* prob, double* step, double* min_cens, double* max_cens);

/* sc_sim_marker: a simulated marker of n subjects with true risk risk[i] = F_k(t0 | x_i) in [0, 1] (kept inside [1e-12, 1 - 1e-12]): score = logit risk + noise e, e ~ N(0, 1),
 * and the predicted risk expit((score - intercept) / slope). noise >= 0 (0 or at least 0.01), slope > 0 (extension, survcore/simulate_marker.hpp).
 * Returns 0, -1 (null pointer, bad size) or -2 (value out of range). */
int sc_sim_marker(int n, const double* risk, double noise, double intercept, double slope, unsigned long long seed, double* score, double* pred);
/* sc_sim_marker_truth: true values of the measures of that marker when the N rows are the covariate distribution. F (N x G row-major): cumulative
 * incidence of the event type at G increasing times that end at the horizon t0 (0 at time 0), non-decreasing in every row, values in [0, 1].
 * out (12): prevalence, AUC(t0), truncated concordance C(t0), Brier score, Brier score without covariates, index of prediction accuracy,
 * observed/expected, ICI, E50, E90, calibration intercept, calibration slope. curve[ncurve]: observed risk at the predicted risks p_curve in
 * (0, 1), NaN outside the range of the marker. nb[nthr], nb_all[nthr]: net benefit of the marker and of treating everybody at the thresholds
 * thr in [0, 1). Returns 0, -1, -2. Sources: survcore/simulate_marker.hpp. */
int sc_sim_marker_truth(int N, int G, const double* F, double noise, double intercept, double slope, int nthr, const double* thr, int ncurve,
                        const double* p_curve, double* out, double* curve, double* nb, double* nb_all);

const char* sc_error_message(int code);

/* sc_fg_path (plan R10c, ADR-033): penalised Fine-Gray regression along a path of lambda (survcore/penfg.hpp). The data arguments
 * (entry ... entry_weights) are those of sc_fg_fit with the same meaning. penalty: 0 lasso, 1 ridge, 2 elastic net (alpha in (0, 1]),
 * 3 adaptive lasso (weights |init|^-nu; init NULL: unpenalised estimate, or the ridge fit of smallest BIC when that fails),
 * 4 SCAD (gamma > 2), 5 MCP (gamma > 1). pen_factor: p factors >= 0 (NULL: 1). standardize: penalty on columns of weighted variance 1.
 * lambda_in: nlambda values, not increasing; NULL: log-spaced from the smallest value with all penalised coefficients zero down to
 * lambda_min_ratio times it. trace_df 0: the trace degrees of freedom of ridge and elastic net are not computed (df and bic
 * NaN, selected[0] -1). nfold 0: no cross-validation; else foldid[n] in 1..nfold. Outputs: lambda [nlambda], beta and se
 * [nlambda x p] (columns of X; se NULL to skip, NaN where not defined), loglik, df, iter, converged, kkt (largest violation of the
 * stationarity conditions, standardised scale), convex, bic, cv and cvse (NaN without folds) [nlambda], pen_weight and init_out [p],
 * selected[3] (0-based index of smallest BIC, largest cv, one-standard-error rule, among converged values of the path; -1 none), bad_col, nevent. Outputs other than
 * lambda, beta and bad_col may be NULL. -1 bad shape, -2 invalid values or an empty fold, -3 no event of the cause in the data or in a
 * training fold, -4 a censoring model or initial fit that fails, -6 constant column *bad_col (0-based), -8 censoring model with entry
 * and strata or cens_group. */
int sc_fg_path(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
               const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
               const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, int penalty, double alpha, double gamma,
               const double* pen_factor, int standardize, int nlambda, const double* lambda_in, double lambda_min_ratio,
               const double* init, double nu, int nfold, const int* foldid, int max_iter, double tol, int trace_df, double* lambda,
               double* beta, double* se, double* loglik, double* df, int* iter, int* converged, double* kkt, int* convex, double* bic, double* cv,
               double* cvse, double* pen_weight, double* init_out, int* selected, int* bad_col, int* nevent);

/* Random forests (rforest.hpp, rforest_est.hpp, rforest_ext.hpp; design note R8D_FOREST_DESIGN.md).
 * family: 0 survival, 1 competing risks, 2 numeric response(s), 3 classes, 4 mixed responses, 5 gradient pseudo-outcomes.
 * splitrule: 0 logrank, 1 logrankscore, 2 maxstat, 3 C index, 4 bs.gradient, 5 conserve, 6 Gray, 7 cause-specific logrank,
 * 8 variance, 9 Gini, 10 Hellinger, 11 covariance weighted, 12 conditional inference.
 * X n x p row-major (NaN missing), xtype 0 numeric, 1 ordered, k >= 2 nominal with codes 0..k-1; Y n x q row-major (survival:
 * time, status, optionally entry), ytype 0 numeric, k >= 2 classes. id, cluster (codes 0..n-1), w, cause_w may be null.
 * ip (13): mtry, nodesize, minimal events, maximal depth (-1 none), nsplit (0 all cut points), sampling (0 with replacement,
 * 1 without, 2 none), honesty, trees per little bag, uniform cut points, covariates per oblique split (0 none), causes,
 * moment (0 quantile, 1 causal, 2 instrumental, 3 score), number of probabilities. dp: sampling fraction, honesty fraction,
 * level of the tests, minimal share of maxstat, then the probabilities.
 * Trees b0 .. b0 + nb - 1; each tree has its own seed, so the result does not depend on nthreads or on the blocks. The trees are
 * written one after another (tree_start nb + 1). inbag nb x n: 0 out of bag, v > 0 times used, v < 0 estimation sample.
 * out_size: nodes, coefficients and level words needed; -7 when a capacity is too small (nothing else is written). */
int sc_rf_grow(int family, int splitrule, int n, int p, int q, const double* X, const int* xtype, const double* Y, const int* ytype, const int* id, const int* cluster, const double* w, const double* cause_w, const int* ip, const double* dp, int b0, int nb, unsigned long long seed, int nthreads, int cap_node, int cap_coef, int cap_bits, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, double* cut, double* miss, double* gain, int* coef_var, double* coef_val, int* level_bits, int* inbag, int* out_size);
/* terminal node (0-based within the tree) of every row of X in every tree: leaf m x ntree */
int sc_rf_apply(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int p, const int* xtype, int m, const double* X, int nthreads, int* leaf);
/* estimate of every terminal node from its estimation members: value nodes x d. estimand: 0 Nelson-Aalen on grid, 1 Kaplan-Meier,
 * 2 cumulative incidences (ncause blocks of ngrid), 3 cause-specific cumulative hazards, 4 mortality (grid: distinct times,
 * weight: their numbers), 5 years lost to each cause up to horizon, 6 response means and class proportions. */
int sc_rf_leaf_values(int estimand, int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int q, const double* Y, const int* ytype, const int* leaf, const int* inbag, int honest, int ngrid, const double* grid, const double* weight, double horizon, int ncause, int nthreads, double* value);
/* ensemble of the terminal values: out m x d; oob (rows = training rows) uses the trees with inbag 0; tree_out (may be null) ntree x m x d */
int sc_rf_average(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int d, const double* value, int m, const int* new_leaf, const int* inbag, int oob, int nthreads, double* out, double* tree_out);
/* estimates from the forest weights. type: 0 the weights (m x n), 1 quantiles at the levels grid, 2 effect from (Y, W),
 * 3 instrumental variable effect from (Y, W, Z), 4 ratio of (numerator, denominator), 5 pooled Kaplan-Meier at the times grid.
 * tree_out (effects, may be null): ntree x m values whose little-bag variance is that of the effect. */
int sc_rf_weighted(int type, int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int q, const double* Y, const int* leaf, const int* inbag, int honest, int m, const int* new_leaf, int oob, int ngrid, const double* grid, int nthreads, double* out, double* tree_out);
/* variance of the ensemble from the tree values (ntree x m): 0 infinitesimal jackknife, 1 jackknife after bootstrap, 2 little bags */
int sc_rf_variance(int ntree, int m, int n, const double* tree, const int* inbag, int method, int group, int subsample, int nthreads, double* var);
/* error of pred (n x d, NaN rows skipped): 0 mean squared error, 1 Brier score of the class block, 2 misclassification,
 * 3 one minus Harrell's C of column col for the events cause (y: time, status), 4 one minus the geometric mean of the class rates,
 * 5 integrated Brier score of the columns col .. col + nclass - 1 (y from column ycol: the rows of sc_rf_brier_data). */
int sc_rf_error(int n, int d, const double* pred, int q, const double* y, int measure, int col, int ycol, int nclass, int cause, double* out);
/* rows of the integrated Brier score (Graf et al. 1999; Gerds & Schumacher 2006): out n x 2 nt, weights (W[k * n + i] of
 * sc_ipcw_weights times trapezoidal width over the range of times) and states (cause by time k; surv: its complement). */
int sc_rf_brier_data(int n, const double* time, const int* status, int cause, int nt, const double* times, const double* W, int surv, double* out);
/* out-of-bag error of the first block, 2 block, ... trees (nstep values); tree: ntree x n x d */
int sc_rf_error_path(int ntree, int n, int d, const double* tree, const int* inbag, int measure, int q, const double* y, int col, int ycol, int nclass, int cause, int block, int nstep, double* out);
/* importance of ngroup covariate groups (group[j] -1 none): out ngroup x nspec. spec nspec x 5: measure, prediction column,
 * response column, classes, cause (as sc_rf_error). type: 0 permutation, 1 random daughter, 2 opposite daughter, 3 conditional
 * permutation (cond p x p), 4 total split statistic (out ngroup). ensemble 1: of the forest error, 0: mean over the trees. */
int sc_rf_vimp(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, int q, const double* Y, const int* inbag, int d, const double* value, int nspec, const int* spec, int type, int ngroup, const int* group, const int* cond, int ensemble, unsigned long long seed, int nthreads, double* out);
/* variance of the importance from K subsamples of size b (sub K x p): subsampling or delete-d jackknife with the full-sample value */
int sc_rf_vimp_variance(int K, int p, const double* sub, const double* full, int n, int b, int jackknife, double* var);
/* minimal depth of each covariate averaged over the trees and the threshold of weak covariates */
int sc_rf_min_depth(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int p, double* depth, double* threshold);
/* partial dependence of covariate xvar: out ngrid x d; ice (may be null) ngrid x n x d */
int sc_rf_partial(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, int d, const double* value, int xvar, int ngrid, const double* xgrid, int nthreads, double* out, double* ice);
/* n x n share of trees with both rows in the same terminal node */
int sc_rf_proximity(int n, int ntree, const int* leaf, const int* inbag, int oob, int nthreads, double* prox);
/* the rows (0-based) in the order of the leaves of the average-linkage tree of the symmetric n x n dissimilarities D; -2: not finite */
int sc_rf_linkage_order(int n, const double* D, int* out);
/* n x n forest distance of sidification clustering */
int sc_rf_distance(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, const int* leaf, int nthreads, double* out);
/* Lower predictive bounds (lpb.hpp; Farina et al. 2026; Ezzatabadipour & Delino, submitted; R9 step S6). grid g values with grid[0] = 0, increasing,
 * ending at tau and containing every observed time up to tau; F1, S, G n x g row-major (cumulative incidence of the cause of interest that defines
 * the bounds, all-cause survival, censoring survival, each at grid points; F1 non-decreasing, G and S in (0, 1]). H1 (n x g, or null: F1): the
 * cumulative incidence of the outcome model in the augmentation and in the outcome regression, for bounds of a model developed elsewhere. time, status (0 censored, 1 cause of interest, 2
 * other cause) of the calibration subjects. beta: nb increasing levels in [0, 1]; alpha in (0, 1). out_w, out_u, out_c (nb): mean of the IPCW
 * and the augmented estimating function and the coverage of the outcome regression; best[3]: index of the largest beta with mean W >= 0,
 * mean U >= 0 and out_c >= 1 - alpha (-1 when none). */
int sc_lpb_calibrate(int n, int g, const double* grid, const double* time, const int* status, const double* F1, const double* H1, const double* S,
                     const double* G, int nb, const double* beta, double alpha, int nthreads, double* out_w, double* out_u, double* out_c, int* best);
/* nested bounds L_beta(x) = inf{t : F1(t | x) >= beta} (tau when empty): out n x nb */
int sc_lpb_bounds(int n, int g, const double* grid, const double* F1, int nb, const double* beta, double* out);
/* Royston-Sauerbrei D and R2_D of the prognostic index pi (dstat.hpp; Collett 2015, sec. 3.12.1): out = D, se, lower, upper, R2_D, R2 lower,
 * R2 upper, beta of the scores, loglik. ties 0 Breslow, 1 Efron. -3 when the Cox fit of the scores does not converge, -4 with fewer than
 * 2 events. */
int sc_dstat(int n, const double* time, const int* status, const double* pi, int ties, double level, double* out);
/* values of a ROC curve (m points, thr from the highest down, as sc_roc_cd) at nq thresholds: out nq x 4 = sens, spec, ppv, npv of the
 * positives with predictor >= threshold; ppv and npv by Bayes' rule from sens, spec and the prevalence ppv[m-1] / (ppv[m-1] + npv[0]) of the curve, NaN when undefined */
int sc_roc_at(int m, const double* thr, const double* sens, const double* spec, const double* ppv, const double* npv, int nq, const double* q, double* out);
/* Tables and distances of stored trees (treerep.hpp; Banerjee et al. 2012, Laabs et al. 2024; R9 step S5).
 * sc_rf_tree_table: tree b (0-based): parent (-1 root), depth (root 0), weighted rows, events of any cause and of `cause` in every node
 * (internal nodes add their daughters); leaf n x ntree from sc_rf_apply, w (may be null) row weights, status 0 censored / k cause k
 * (may be null: no events). Outputs have the nodes of tree b as length. */
int sc_rf_tree_table(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int b, int n, const int* leaf, const double* w, const int* status, int cause, int* out_parent, int* out_depth, double* out_rows, double* out_ev_all, double* out_ev_cause);
/* ntree x ntree distances. type: 0 d0 (covariates used), 1 d1 (pairs of rows in the same node; leaf n x ntree), 2 d2 (pred ntree x m x d
 * node summaries per row; NaN left out), 3 d1 weighted by d0, 4 weighted splitting variables. */
int sc_rf_tree_distance(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int type, int p, int n, const int* leaf, int m, int d, const double* pred, int nthreads, double* out);
/* mean distance of every tree to the others and the index of the smallest (0-based) */
int sc_rf_representative(int ntree, const double* dist, double* mean_out, int* best);
/* one imputation step of the cells flagged in missing (n x p): out n x p */
int sc_rf_impute(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, const int* missing, const int* leaf, const int* inbag, int honest, int nthreads, double* out);
/* synthetic rows of an unsupervised forest: 0 independent marginals, 1 uniform ranges */
int sc_rf_synthetic(int n, int p, const double* X, const int* xtype, int method, unsigned long long seed, double* out);
/* number m of sidified main features */
int sc_rf_sid_count(int p, const int* xtype);
/* sidification: main_out n x m, inter n x m (m - 1) / 2, their types (0 numeric, 4 levels) and the dummy flags */
int sc_rf_sidify(int n, int p, const double* X, const int* xtype, double delta, double* main_out, double* inter, int* inter_type, int* dummy);
/* candidate score sets of an ordinal forest: border nset x (J + 1) on [0, 1], score nset x J */
int sc_rf_ordinal_sets(int J, int nset, int nperm, unsigned long long seed, double* border, double* score);
/* class 0..J-1 of the predictions z (-1 missing) */
int sc_rf_ordinal_class(int n, int J, const double* z, const double* border, int* out);
/* ordinal forest: plurality vote of the classes of the trees (Hornung 2020, sec. 2.2). tree: ntree x m values; inbag:
   ntree x m in-bag codes, used when oob != 0 (m = training rows); out: class 0..J-1 of m rows, -1 without a tree. */
int sc_rf_ordinal_vote(int ntree, int m, int J, const double* tree, const int* inbag, int oob, const double* border, int* out);
/* sum of the weighted Youden indices of the classes */
int sc_rf_ordinal_performance(int n, int J, const int* y, const int* yhat, const double* weight, double* out);
/* E[y(T) | T > grid_k] from survival curves (n x K): target 0 time restricted to horizon, 1 survival beyond it */
int sc_rf_survival_q(int n, int K, const double* grid, const double* S, double horizon, int target, double* Q);
/* doubly robust numerator and denominator of the causal survival forest; -2 when a censoring probability is zero */
int sc_rf_causal_survival(int n, int K, const double* grid, const double* SC, const double* Q, const double* q0, const double* W, const double* e, const double* m, const double* time, const int* event, double horizon, int target, double* num, double* den);
/* augmented inverse probability weighted average effect: scores tau + (num - tau den) / (e (1 - e)) with num = (W - e)(Y - m),
 * den = (W - e)^2 for an uncensored outcome; gamma (may be null) receives them. keep null or flags of the rows used. */
int sc_rf_average_effect(int n, const double* tau, const double* num, const double* den, const double* e, const int* cluster, const int* keep, double* est, double* se, double* gamma);
/* class 0..nclass-1 of each row of probabilities (n x nclass; -1 missing): the largest prob / prior, the quantile classifier of
 * O'Brien & Ishwaran (2019) for two classes with prior the class shares; prior null: the largest probability. */
int sc_rf_classify(int n, int nclass, const double* prob, const double* prior, int* out);
/* holdout importance (Lu & Ishwaran 2018): error of the forest grown without the covariates minus that of the forest with them */
int sc_rf_holdout(int n, int d_without, const double* without, int d_with, const double* with_x, int q, const double* y, int measure,
                  int col, int ycol, int nclass, int cause, double* out);

#ifdef __cplusplus
}
#endif
