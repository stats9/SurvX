// SurvX: thin wrappers that adapt the C API of the core (survcore/survcore.h) to R's .C interface.
#include "rwrap.h"
#include "survcore/survcore.h"

#define R_NO_REMAP
#define STRICT_R_HEADERS
#include <R.h>
#include <R_ext/Random.h>

namespace {
// every random draw of the core comes from R's generator while an RStream exists: the state is read
// from .Random.seed, R_unif_index gives the indices (as sample.int does), and the state is written back
double r_index(double n) { return R_unif_index(n); }
struct RStream {
  // use_r = false (rng = "core"): R's generator is neither read nor written and the core draws from
  // its own splitmix64 generator seeded by the call's seed
  bool on;
  explicit RStream(bool use_r = true) : on(use_r) { if (on) { GetRNGstate(); sc_set_index_source(r_index); } else sc_set_index_source(nullptr); }
  ~RStream() { sc_set_index_source(nullptr); if (on) PutRNGstate(); }
  RStream(const RStream&) = delete;
  RStream& operator=(const RStream&) = delete;
};
// the seed of the core's generator (R passes a whole number as a double)
static unsigned long long u64(double x) { return static_cast<unsigned long long>(static_cast<long long>(x)); }
inline void put(const sc_fit_info& f, double* d, int* i) {
  d[0] = f.loglik_init; d[1] = f.loglik; d[2] = f.grad_maxabs;
  i[0] = f.iterations; i[1] = f.converged; i[2] = f.flags; i[3] = f.n_events;
}
}  // namespace

extern "C" {
void SX_km(int* n, double* time, int* status, double* out_time, double* out_nrisk, double* out_nevent, double* out_surv, double* out_se, int* m, int* rc) {
  *rc = sc_kaplan_meier(*n, time, status, nullptr, out_time, out_nrisk, out_nevent, out_surv, out_se, m);
}
void SX_rmst(int* n, double* time, int* status, double* tau, double* mean, double* se, int* rc) {
  *rc = sc_rmst(*n, time, status, *tau, mean, se);
}
void SX_aj(int* n, int* has_e, double* entry, double* time, int* cause, int* K, int* vtype, double* out_time, double* out_surv, double* out_cif, double* out_se, int* m, int* rc) {
  *rc = sc_aalen_johansen_ext(*n, *has_e ? entry : nullptr, time, cause, *K, *vtype, out_time, out_surv, out_cif, out_se, m);
}
void SX_rmtl(int* n, int* has_e, double* entry, double* time, int* cause, int* K, int* k, int* vtype, int* nt, double* tau, double* mean, double* se, double* cov, int* rc) {
  *rc = sc_rmtl(*n, *has_e ? entry : nullptr, time, cause, *K, *k, *vtype, *nt, tau, mean, se, cov);
}
void SX_aiptw_cif(int* n, int* K, int* nt, int* ng, double* grid, double* tau, double* time, int* status, int* cause, int* arm, double* e,
                  double* Fobs, double* Sobs, double* Gobs, double* Fa, int* has_dl, double* dLam, int* augment, int* s_left, int* has_cw, double* cw, int* p, double* X, double* P, int* target,
                  int* focal, double* w, int* has_cluster, int* cluster, double* psi, double* se, double* diff, double* diff_se, double* ratio, double* lratio_se, int* rc) {
  *rc = sc_aiptw_cif(*n, *K, *nt, *ng, grid, tau, time, status, *cause, arm, e, Fobs, Sobs, Gobs, Fa, *has_dl ? dLam : nullptr, *augment, *s_left, *has_cw ? cw : nullptr, *p,
                     *p > 0 ? X : nullptr, P, *target, *focal, w, *has_cluster ? cluster : nullptr, psi, se, diff, diff_se, ratio, lratio_se);
}
void SX_mvn_maxabs(int* p, double* corr, int* B, double* seed, double* level, double* observed, double* crit, double* p_value, int* rc, int* use_r) {
  RStream rs(*use_r != 0);
  *rc = sc_mvn_maxabs(*p, corr, *B, u64(*seed), *level, *observed, crit, p_value);
}
void SX_wald_quad(int* p, double* est, double* cov, double* stat, double* p_value, int* rc) {
  *rc = sc_wald_quadratic(*p, est, cov, stat, p_value);
}
void SX_cox2(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, int* max_iter, double* tol, double* beta, double* var, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_coxph_ext(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr,
                     *has_o ? offset : nullptr, *ties, *max_iter, *tol, beta, var, &f);
  put(f, info_d, info_i);
}
void SX_coxph_tv_batch(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, int* max_iter, double* tol, int* m, double* et, int* nb, double* B, int* nfit, int* start, int* src, int* bcol, int* threads, double* loglik, int* converged, double* beta, double* var, int* rc) {
  *rc = sc_coxph_tv_batch(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr, *ties, 
                          *max_iter, *tol, *m, et, *nb, B, *nfit, start, src, bcol, *threads, loglik, converged, beta, var);
}
void SX_coxph_tv_score(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, int* m, double* et, int* nb, double* B, int* q, int* src, int* bcol, double* beta, double* U, int* rc) {
  *rc = sc_coxph_tv_score(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr, *ties, 
                          *m, et, *nb, B, *q, src, bcol, beta, U);
}
void SX_coxph_tv_baseline(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, int* m, double* et, int* nb, double* B, int* q, int* src, int* bcol, double* beta, double* out_time, double* out_cumhaz, int* out_strata, int* nout, int* rc) {
  *rc = sc_coxph_tv_baseline(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr, *ties, 
                          *m, et, *nb, B, *q, src, bcol, beta, out_time, out_cumhaz, out_strata, nout);
}
void SX_cox2_baseline(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, double* beta, double* out_time, double* out_cumhaz, int* out_strata, int* m, int* rc) {
  *rc = sc_coxph_ext_baseline(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr,
                              *has_o ? offset : nullptr, *ties, beta, nullptr, out_time, out_cumhaz, out_strata, m);
}
void SX_cox_resid(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, double* beta, double* mart, double* xbar, int* rc) {
  *rc = sc_coxph_resid(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr,
                       *has_o ? offset : nullptr, *ties, beta, mart, xbar);
}
void SX_cox_score(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* has_strata, int* strata, double* X, int* has_w, double* weights, int* has_o, double* offset, int* ties, double* beta, double* U, int* rc) {
  *rc = sc_coxph_score(*n, *p, *has_entry ? entry : nullptr, time, status, *has_strata ? strata : nullptr, X, *has_w ? weights : nullptr,
                       *has_o ? offset : nullptr, *ties, beta, U);
}
void SX_fg(int* n, int* p, double* time, int* cause, double* X, int* interest, int* max_iter, double* tol, double* beta, double* var_model, double* var_robust, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_finegray(*n, *p, time, cause, X, *interest, *max_iter, *tol, beta, var_model, var_robust, &f);
  put(f, info_d, info_i);
}
void SX_fg_baseline(int* n, int* p, double* time, int* cause, double* X, int* interest, double* beta, double* out_time, double* out_cumhaz, int* m, int* rc) {
  *rc = sc_finegray_baseline(*n, *p, time, cause, X, *interest, beta, nullptr, out_time, out_cumhaz, m);
}
void SX_csc_cif(int* n, int* p, double* time, int* cause, double* X, int* K, double* betas, int* ties, int* n_new, double* Xnew, int* product_limit, int* has_o, double* offset, int* has_oc, double* offset_cause, double* offset_new, double* offset_cause_new, int* nt, double* times, double* out_time, double* out_cif, int* m, int* capped, int* rc) {
  *rc = sc_csc_cif(*n, *p, time, cause, X, *has_o ? offset : nullptr, *has_oc ? offset_cause : nullptr, *K, betas, *ties, *n_new, Xnew,
                   *has_o ? offset_new : nullptr, *has_oc ? offset_cause_new : nullptr, *product_limit, *nt, times, out_time, out_cif, m, capped);
}
void SX_logrank(int* n, double* time, int* status, int* group, int* K, int* has_strata, int* strata, double* rho, double* stat, int* df, double* p_value, double* out_obs, double* out_exp, double* out_var, int* rc) {
  *rc = sc_logrank(*n, time, status, group, *K, *has_strata ? strata : nullptr, *rho, stat, df, p_value, out_obs, out_exp, out_var);
}
void SX_area(int* n, int* has_e, double* entry, double* time, int* status, int* group, int* cause, double* t1, double* t2, int* B, int* mult, double* stat, double* p_value, double* out_boot, double* out_range, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_area_test(*n, *has_e ? entry : nullptr, time, status, group, *cause, *t1, *t2, *B, *mult, u64(*seed), stat, p_value, out_boot, out_range);
}
void SX_aj_diff_band(int* n, int* has_e, double* entry, double* time, int* status, int* group, int* cause, double* t1, double* t2, double* alpha, int* B, int* mult, int* m, double* out_time, double* out_diff, double* out_lower, double* out_upper, double* stat, double* p_value, double* q, double* out_range, double* out_sup, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_aj_diff_band(*n, *has_e ? entry : nullptr, time, status, group, *cause, *t1, *t2, *alpha, *B, *mult, u64(*seed), m, out_time, out_diff, out_lower, out_upper, stat, p_value, q, out_range, out_sup);
}
void SX_aj_band(int* n, int* has_e, double* entry, double* time, int* status, int* cause, int* type, double* alpha, double* c_lo, double* c_hi, double* t1, double* t2, int* B, int* mult, int* m, double* out_time, double* out_F, double* out_sigma2, double* out_lower, double* out_upper, double* q, double* out_range, double* out_sup, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_aj_band(*n, *has_e ? entry : nullptr, time, status, *cause, *type, *alpha, *c_lo, *c_hi, *t1, *t2, *B, *mult, u64(*seed), m, out_time, out_F, out_sigma2, out_lower, out_upper, q, out_range, out_sup);
}
void SX_gray(int* n, double* time, int* cause, int* group, int* K, int* has_strata, int* strata, int* interest, double* rho, double* stat, int* df, double* p_value, double* out_score, double* out_var, int* rc) {
  *rc = sc_gray_test(*n, time, cause, group, *K, *has_strata ? strata : nullptr, *interest, *rho, stat, df, p_value, out_score, out_var);
}
void SX_direct_knots(int* n, double* time, int* cause, int* k, int* df, double* out_knots, int* n_knots, int* rc) {
  *rc = sc_directcif_default_knots(*n, time, cause, *k, *df, out_knots, n_knots);
}
void SX_direct_fit(int* n, int* p, int* K, double* time, int* cause, double* X, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* constraint, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, double* diag, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_directcif_fit(*n, *p, *K, time, cause, X, alpha_free, alpha_value, baseline, n_knots, knots, *constraint,
                         *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f, diag);
  put(f, info_d, info_i);
}
void SX_direct_fit2(int* n, int* p, int* K, int* estimation, int* interest, int* has_entry, double* entry, double* time, int* has_time2, double* time2, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* constraint, int* has_cg, int* cens_group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* grid, int* has_cl, int* cluster, int* n_cluster, int* has_init, double* init, int* max_iter, double* tol, int* robust, double* theta, double* var_model, double* var_robust, int* analytic, double* var_analytic, double* cens_beta, double* cens_var, double* trunc_beta, double* trunc_var, double* info_d, int* info_i, int* has_diag, double* diag, int* rc, int* threads) {
  sc_fit_info f = sc_fit_info();
  const bool pc = *p_cens > 0, pt = *p_trunc > 0;
  *rc = sc_directcif_fit2(*n, *p, *K, *estimation, *interest, *has_entry ? entry : nullptr, time, *has_time2 ? time2 : nullptr, cause, X,
                          *has_w ? w : nullptr, *has_off ? off : nullptr, *nv, *nv ? V : nullptr, *nv ? vuse : nullptr,
                          alpha_free, alpha_value, baseline, n_knots, knots, *constraint, *has_cg ? cens_group : nullptr, *cens_model,
                          *p_cens, pc ? Z_cens : nullptr, *p_trunc, pt ? Z_trunc : nullptr, *entry_weights, *grid,
                          *has_cl ? cluster : nullptr, *n_cluster, *has_init ? init : nullptr, *max_iter, *tol,
                          theta, var_model, *robust ? var_robust : nullptr, *analytic ? var_analytic : nullptr, nullptr,
                          pc ? cens_beta : nullptr, pc ? cens_var : nullptr, pt ? trunc_beta : nullptr, pt ? trunc_var : nullptr, &f,
                          *has_diag ? diag : nullptr, *threads);
  put(f, info_d, info_i);
}
void SX_cond_limit(int* m, int* family, double* par, int* at_limit, int* rc) { *rc = sc_cond_limit(*m, family, par, at_limit); }
void SX_wald_subset(int* P, double* theta, double* var, int* nq, int* idx, double* theta0, double* stat, double* p_value, int* rc) {
  *rc = sc_wald_subset(*P, theta, var, *nq, idx, theta0, stat, p_value);
}
void SX_direct_score_test(int* n, int* p, int* K, int* has_entry, double* entry, double* time, int* has_time2, double* time2, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, int* nq, int* idx, int* robust, int* has_cl, int* cluster, int* n_cluster, double* loglik, double* stat, double* p_value, int* rc) {
  *rc = sc_directcif_score_test(*n, *p, *K, *has_entry ? entry : nullptr, time, *has_time2 ? time2 : nullptr, cause, X, *has_w ? w : nullptr,
                                *has_off ? off : nullptr, *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, alpha_free, alpha_value, baseline,
                                n_knots, knots, theta, *nq, idx, *robust, *has_cl ? cluster : nullptr, *n_cluster, loglik, stat, p_value);
}
void SX_direct_cumres_time(int* n, int* p, int* K, int* has_entry, double* entry, double* time, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, int* has_cl, int* cluster, int* n_cluster, int* max_grid, int* group, int* G, int* B, int* mult, int* nkeep, int* m, double* grid, double* obs, double* sd, double* sup, double* pval, double* supg, double* pvalg, double* sims, double* var, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_directcif_cumres_time(*n, *p, *K, *has_entry ? entry : nullptr, time, cause, X, *has_w ? w : nullptr, *has_off ? off : nullptr,
                                 *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, alpha_free, alpha_value, baseline, n_knots, knots, theta,
                                 *has_cl ? cluster : nullptr, *n_cluster, *max_grid, group, *G, *B, *mult, u64(*seed), *nkeep, m, grid,
                                 obs, sd, sup, pval, supg, pvalg, sims, var);
}
void SX_direct_cumres_resid(int* n, int* p, int* K, int* has_entry, double* entry, double* time, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, int* has_cl, int* cluster, int* n_cluster, int* kcause, int* xtype, int* xcol, int* omnibus, int* max_grid_t, int* max_grid_z, int* B, int* mult, int* nkeep, int* mt, int* mz, double* grid_t, double* grid_z, double* obs, double* sup, double* pval, double* sims, double* var, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_directcif_cumres_resid(*n, *p, *K, *has_entry ? entry : nullptr, time, cause, X, *has_w ? w : nullptr, *has_off ? off : nullptr,
                                  *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, alpha_free, alpha_value, baseline, n_knots, knots, theta,
                                  *has_cl ? cluster : nullptr, *n_cluster, *kcause, *xtype, *xcol, *omnibus, *max_grid_t, *max_grid_z, *B,
                                  *mult, u64(*seed), *nkeep, mt, mz, grid_t, grid_z, obs, sup, pval, sims, var);
}
void SX_direct_cumres_time_w(int* n, int* p, int* K, int* interest, int* has_entry, double* entry, double* time, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* has_grp, int* grp, int* cens_model, int* p_cens, double* Zc, int* p_trunc, double* Zt, int* entry_weights, int* max_iter, double* tol, double* theta, int* has_cl, int* cluster, int* n_cluster, int* max_grid, int* group, int* G, int* B, int* mult, int* nkeep, int* m, double* grid, double* obs, double* sd, double* sup, double* pval, double* supg, double* pvalg, double* sims, double* var, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_directcif_cumres_time_w(*n, *p, *K, *interest, *has_entry ? entry : nullptr, time, cause, X, *has_w ? w : nullptr, *has_off ? off : nullptr, *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, alpha_free, alpha_value, baseline, n_knots, knots, *has_grp ? grp : nullptr, *cens_model, *p_cens, *p_cens ? Zc : nullptr, *p_trunc, *p_trunc ? Zt : nullptr, *entry_weights, *max_iter, *tol, theta, *has_cl ? cluster : nullptr, *n_cluster, *max_grid, group, *G, *B, *mult, u64(*seed), *nkeep, m, grid, obs, sd, sup, pval, supg, pvalg, sims, var);
}
void SX_direct_cumres_resid_w(int* n, int* p, int* K, int* interest, int* has_entry, double* entry, double* time, int* cause, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* has_grp, int* grp, int* cens_model, int* p_cens, double* Zc, int* p_trunc, double* Zt, int* entry_weights, int* max_iter, double* tol, double* theta, int* has_cl, int* cluster, int* n_cluster, int* xtype, int* xcol, int* omnibus, int* max_grid_t, int* max_grid_z, int* B, int* mult, int* nkeep, int* mt, int* mz, double* grid_t, double* grid_z, double* obs, double* sup, double* pval, double* sims, double* var, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_directcif_cumres_resid_w(*n, *p, *K, *interest, *has_entry ? entry : nullptr, time, cause, X, *has_w ? w : nullptr, *has_off ? off : nullptr, *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, alpha_free, alpha_value, baseline, n_knots, knots, *has_grp ? grp : nullptr, *cens_model, *p_cens, *p_cens ? Zc : nullptr, *p_trunc, *p_trunc ? Zt : nullptr, *entry_weights, *max_iter, *tol, theta, *has_cl ? cluster : nullptr, *n_cluster, *xtype, *xcol, *omnibus, *max_grid_t, *max_grid_z, *B, *mult, u64(*seed), *nkeep, mt, mz, grid_t, grid_z, obs, sup, pval, sims, var);
}
void SX_direct_predict2(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* nv, int* vuse, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* has_off, double* off, double* Vnew, int* nt, double* times, int* average, double* out_cif, double* out_se, int* rc) {
  *rc = sc_directcif_predict2(*p, *K, alpha_free, alpha_value, baseline, n_knots, knots, *nv, *nv ? vuse : nullptr, theta,
                              *has_var ? var : nullptr, *k, *n_new, Xnew, *has_off ? off : nullptr, *nv ? Vnew : nullptr, *nt, times,
                              *average, out_cif, *has_var ? out_se : nullptr);
}
void SX_direct_predict(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_directcif_predict(*p, *K, alpha_free, alpha_value, baseline, n_knots, knots, theta, *has_var ? var : nullptr, *k, *n_new, Xnew, *nt, times,
                             out_cif, *has_var ? out_se : nullptr);
}
void SX_brier(int* n, double* time, int* cause, int* interest, double* pred, double* t, double* brier, double* brier_null, double* ipa, int* rc) {
  *rc = sc_brier(*n, time, cause, *interest, pred, *t, brier, brier_null, ipa);
}
void SX_auc(int* n, double* time, int* cause, int* interest, double* pred, double* t, double* auc, int* rc) {
  *rc = sc_auc(*n, time, cause, *interest, pred, *t, auc);
}
void SX_calibration(int* n, double* time, int* cause, int* interest, double* pred, double* t, int* groups, double* out_mean_pred, double* out_observed, double* out_size, double* error, int* m, int* has_cw, double* cw, int* rc) {
  *rc = sc_calibration(*n, time, cause, *interest, pred, *t, *groups, out_mean_pred, out_observed, out_size, error, m, *has_cw ? cw : nullptr);
}
void SX_subdist_fit(int* n, int* p, double* time, int* cause, double* X, int* interest, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* grid, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var_robust, double* var_model, double* info_d, int* info_i, int* n_support, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_subdist_fit(*n, *p, time, cause, X, *interest, *alpha_free, *alpha_value, *baseline, *n_knots, knots, *grid,
                       *has_init ? init : nullptr, *max_iter, *tol, theta, var_robust, var_model, &f, n_support);
  put(f, info_d, info_i);
}
void SX_subdist_var_ipcw(int* n, int* p, double* time, int* cause, double* X, int* interest, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, double* var_model, double* var, int* rc) {
  *rc = sc_subdist_var_ipcw(*n, *p, time, cause, X, *interest, *alpha_free, *alpha_value, *baseline, *n_knots, knots, theta, var_model, var);
}
void SX_constrained_predict(int* p, int* alpha_free, double* alpha_value, int* baseline, int* family, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_constrained_predict(*p, *alpha_free, *alpha_value, *baseline, *family, theta, *has_var ? var : nullptr, *k, *n_new, Xnew, *nt, times,
                               out_cif, *has_var ? out_se : nullptr);
}
void SX_constrainedK_predict(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* family, double* theta, int* has_var, double* var, int* k, int* average, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_constrainedK_predict(*p, *K, *alpha_free, *alpha_value, *baseline, family, theta, *has_var ? var : nullptr, *k, *average, *n_new, Xnew, *nt, times,
                                out_cif, *has_var ? out_se : nullptr);
}
// constrained model with covariates of the G_k: W = V = X, the flags (K - 1) x p (row-major) select
// the columns of X for the time ratio (wuse) and the shape (vuse) of each competing cause
// constrained model with delayed entry, case weights and clusters (ADR-029): W = V = X, the flags (K - 1) x p (row-major) select
// the columns of X for the time ratio (wuse) and the shape (vuse) of each competing cause
void SX_constrainedK_fit2(int* n, int* p, int* has_entry, double* entry, double* time, int* cause, double* X, int* K, int* has_w, double* w, int* alpha_free, double* alpha_value, int* baseline, int* family, int* wuse, int* vuse, int* has_cl, int* cluster, int* n_cluster, int* has_init, double* init, int* max_iter, double* tol, int* robust, double* theta, double* var_model, double* var_robust, double* info_d, int* info_i, int* rc, int* threads) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_constrainedK_fit2(*n, *p, *has_entry ? entry : nullptr, time, cause, X, *K, *has_w ? w : nullptr, *alpha_free, *alpha_value,
                             *baseline, family, *p, X, wuse, *p, X, vuse, *has_cl ? cluster : nullptr, *has_cl ? *n_cluster : 0,
                             *has_init ? init : nullptr, *max_iter, *tol, theta, var_model, *robust ? var_robust : nullptr, &f, *threads);
  put(f, info_d, info_i);
}
void SX_constrainedK_predict_cov(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* family, int* wuse, int* vuse, double* theta, int* has_var, double* var, int* k, int* average, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_constrainedK_predict_cov(*p, *K, *alpha_free, *alpha_value, *baseline, family, *p, wuse, *p, vuse, theta, *has_var ? var : nullptr,
                                    *k, *average, *n_new, Xnew, Xnew, Xnew, *nt, times, out_cif, *has_var ? out_se : nullptr);
}
// model-based restricted mean time lost of the direct models (sc_directcif_rmtl2, sc_constrainedK_rmtl_cov, sc_constrained_rmtl)
void SX_direct_rmtl2(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* nv, int* vuse, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* has_off, double* off, double* Vnew, int* nt, double* taus, int* average, double* out, double* out_se, int* rc) {
  *rc = sc_directcif_rmtl2(*p, *K, alpha_free, alpha_value, baseline, n_knots, knots, *nv, *nv ? vuse : nullptr, theta,
                           *has_var ? var : nullptr, *k, *n_new, Xnew, *has_off ? off : nullptr, *nv ? Vnew : nullptr, *nt, taus,
                           *average, out, *has_var ? out_se : nullptr);
}
void SX_constrainedK_rmtl(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* family, int* has_cov, int* wuse, int* vuse, double* theta, int* has_var, double* var, int* k, int* average, int* n_new, double* Xnew, int* nt, double* taus, double* out, double* out_se, int* rc) {
  *rc = sc_constrainedK_rmtl_cov(*p, *K, *alpha_free, *alpha_value, *baseline, family, *has_cov ? *p : 0, *has_cov ? wuse : nullptr,
                                 *has_cov ? *p : 0, *has_cov ? vuse : nullptr, theta, *has_var ? var : nullptr, *k, *average, *n_new, Xnew,
                                 *has_cov ? Xnew : nullptr, *has_cov ? Xnew : nullptr, *nt, taus, out, *has_var ? out_se : nullptr);
}
void SX_constrained_rmtl(int* p, int* alpha_free, double* alpha_value, int* baseline, int* family, double* theta, int* has_var, double* var, int* k, int* average, int* n_new, double* Xnew, int* nt, double* taus, double* out, double* out_se, int* rc) {
  *rc = sc_constrained_rmtl(*p, *alpha_free, *alpha_value, *baseline, *family, theta, *has_var ? var : nullptr, *k, *average, *n_new, Xnew,
                            *nt, taus, out, *has_var ? out_se : nullptr);
}
void SX_direct_predict_mean(int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_directcif_predict_mean(*p, *K, alpha_free, alpha_value, baseline, n_knots, knots, theta, *has_var ? var : nullptr, *k, *n_new, Xnew, *nt, times,
                                  out_cif, *has_var ? out_se : nullptr);
}
void SX_constrained_predict_mean(int* p, int* alpha_free, double* alpha_value, int* baseline, int* family, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* nt, double* times, double* out_cif, double* out_se, int* rc) {
  *rc = sc_constrained_predict_mean(*p, *alpha_free, *alpha_value, *baseline, *family, theta, *has_var ? var : nullptr, *k, *n_new, Xnew, *nt, times,
                                    out_cif, *has_var ? out_se : nullptr);
}
void SX_cif_bootstrap(int* model, int* n, int* p, double* time, int* cause, double* X, int* has_o, double* offset, int* has_oc, double* offset_cause, int* K, int* interest, int* ties, int* product_limit, int* adjust, int* n_new, double* Xnew, double* offset_new, double* offset_cause_new, int* average, int* nt, double* times, int* B, double* level, double* out_est, double* out_se, double* out_lower, double* out_upper, int* n_ok, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_cif_bootstrap(*model, *n, *p, time, cause, X, *has_o ? offset : nullptr, *has_oc ? offset_cause : nullptr, *K, *interest, *ties, *product_limit, *adjust, *n_new, Xnew,
                         *has_o ? offset_new : nullptr, *has_oc ? offset_cause_new : nullptr, *average, *nt, times, *B,
                         u64(*seed), *level, out_est, out_se, out_lower, out_upper, n_ok);
}
void SX_par_fit(int* n, int* p, int* dist, int* aft, int* nk, double* knots, int* has_entry, double* entry, double* time, int* status, double* X, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_par_fit(*n, *p, *dist, *aft, *nk, knots, *has_entry ? entry : nullptr, time, status, X, *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f);
  put(f, info_d, info_i);
}
void SX_par_fit2(int* n, int* p, int* dist, int* aft, int* rp_scale, int* nk, double* knots, int* has_entry, double* entry, double* time, int* has_time2, double* time2, int* type, double* X, int* has_w, double* w, int* has_off, double* off, int* has_bh, double* bh, int* nv, double* V, int* vuse, int* has_cl, int* cluster, int* n_cluster, int* has_init, double* init, int* max_iter, double* tol, int* robust, double* theta, double* var_model, double* var_robust, double* score, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_par_fit2(*n, *p, *dist, *aft, *rp_scale, *nk, knots, *has_entry ? entry : nullptr, time, *has_time2 ? time2 : nullptr,
                    type, X, *has_w ? w : nullptr, *has_off ? off : nullptr, *has_bh ? bh : nullptr, *nv, *nv ? V : nullptr,
                    *nv ? vuse : nullptr, *has_cl ? cluster : nullptr, *n_cluster, *has_init ? init : nullptr, *max_iter, *tol,
                    theta, var_model, *robust ? var_robust : nullptr, *robust ? score : nullptr, &f);
  put(f, info_d, info_i);
}
void SX_par_predict2(int* dist, int* aft, int* rp_scale, int* nk, double* knots, int* p, int* nv, int* vuse, double* theta, int* has_var, double* var, int* n_new, double* Xnew, int* has_off, double* off, double* Vnew, int* nt, double* times, int* type, int* average, double* out, double* out_se, int* rc) {
  *rc = sc_par_predict2(*dist, *aft, *rp_scale, *nk, knots, *p, *nv, *nv ? vuse : nullptr, theta, *has_var ? var : nullptr, *n_new, Xnew,
                        *has_off ? off : nullptr, *nv ? Vnew : nullptr, *nt, times, *type, *average, out, *has_var ? out_se : nullptr);
}
void SX_par_residuals2(int* dist, int* aft, int* rp_scale, int* nk, double* knots, int* p, int* nv, int* vuse, double* theta, int* n, double* X, int* has_off, double* off, double* V, double* time, int* has_entry, double* entry, int* status, int* type, double* out, int* rc) {
  *rc = sc_par_residuals2(*dist, *aft, *rp_scale, *nk, knots, *p, *nv, *nv ? vuse : nullptr, theta, *n, X, *has_off ? off : nullptr,
                          *nv ? V : nullptr, time, *has_entry ? entry : nullptr, status, *type, out);
}
void SX_par_predict(int* dist, int* aft, int* nk, double* knots, int* p, double* theta, int* has_var, double* var, int* n_new, double* Xnew, int* nt, double* times, int* type, int* average, double* out, double* out_se, int* rc) {
  *rc = sc_par_predict(*dist, *aft, *nk, knots, *p, theta, *has_var ? var : nullptr, *n_new, Xnew, *nt, times, *type, *average, out, *has_var ? out_se : nullptr);
}
void SX_parcsc_predict(int* K, int* dist, int* aft, int* nk, double* knots, int* p, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* nt, double* times, double* tmax, int* average, double* out, double* out_se, int* rc) {
  *rc = sc_parcsc_predict(*K, dist, aft, nk, knots, *p, theta, *has_var ? var : nullptr, *k, *n_new, Xnew, *nt, times, *tmax, *average, out, *has_var ? out_se : nullptr);
}
void SX_parcsc_predict2(int* K, int* dist, int* aft, int* nk, double* knots, int* p, int* nv, int* vuse, double* theta, int* has_var, double* var, int* k, int* n_new, double* Xnew, int* has_off, double* off, double* Vnew, int* nt, double* times, double* tmax, int* average, double* out, double* out_se, int* threads, int* rc) {
  *rc = sc_parcsc_predict2(*K, dist, aft, nk, knots, *p, *nv, *nv ? vuse : nullptr, theta, *has_var ? var : nullptr, *k, *n_new, Xnew,
                           *has_off ? off : nullptr, *nv ? Vnew : nullptr, *nt, times, *tmax, *average, out, *has_var ? out_se : nullptr, *threads);
}
void SX_cure_fit(int* n, int* pl, int* pc, int* dist, int* aft, int* nk, double* knots, int* mixture, int* has_entry, double* entry, double* time, int* status, double* Xl, double* Xc, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_cure_fit(*n, *pl, *pc, *dist, *aft, *nk, knots, *mixture, *has_entry ? entry : nullptr, time, status, Xl, Xc,
                    *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f);
  put(f, info_d, info_i);
}
void SX_cure_fit2(int* n, int* pl, int* pc, int* dist, int* aft, int* nk, double* knots, int* mixture, int* has_entry, double* entry, double* time, int* status, double* Xl, double* Xc, int* has_w, double* w, int* has_cl, int* cluster, int* n_cluster, int* has_init, double* init, int* max_iter, double* tol, int* robust, double* theta, double* var_model, double* var_robust, double* score, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_cure_fit2(*n, *pl, *pc, *dist, *aft, *nk, knots, *mixture, *has_entry ? entry : nullptr, time, status, Xl, Xc,
                     *has_w ? w : nullptr, *has_cl ? cluster : nullptr, *n_cluster, *has_init ? init : nullptr, *max_iter, *tol,
                     theta, var_model, *robust ? var_robust : nullptr, *robust ? score : nullptr, &f);
  put(f, info_d, info_i);
}
void SX_cure_predict(int* dist, int* aft, int* nk, double* knots, int* pl, int* pc, int* mixture, double* theta, int* has_var, double* var, int* n_new, double* Xl, double* Xc, int* nt, double* times, int* type, int* average, double* out, double* out_se, int* rc) {
  *rc = sc_cure_predict(*dist, *aft, *nk, knots, *pl, *pc, *mixture, theta, *has_var ? var : nullptr, *n_new, Xl, Xc, *nt, times,
                        *type, *average, out, *has_var ? out_se : nullptr);
}
void SX_cv_folds(int* n, int* folds, int* out, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_cv_folds(*n, *folds, u64(*seed), out);
}
void SX_kernel_hazard(int* m, double* et, double* d, double* Y, double* bw, int* boundary, int* nx, double* x, double* out_h, double* out_se, double* bw_used, int* rc) {
  *rc = sc_kernel_hazard(*m, et, d, Y, *bw, *boundary, *nx, x, out_h, out_se, bw_used);
}
void SX_par_fit_ic(int* n, int* p, int* dist, int* aft, int* nk, double* knots, double* time, double* time2, int* type, double* X, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_par_fit_ic(*n, *p, *dist, *aft, *nk, knots, time, time2, type, X, *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f);
  put(f, info_d, info_i);
}
void SX_direct_fit_ic(int* n, int* p, int* K, double* time, double* time2, int* cause, double* X, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, int* constraint, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, double* diag, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_directcif_fit_ic(*n, *p, *K, time, time2, cause, X, alpha_free, alpha_value, baseline, n_knots, knots, *constraint,
                            *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f, diag);
  put(f, info_d, info_i);
}
void SX_turnbull(int* n, double* L, double* R, int* has_w, double* w, int* max_iter, double* tol, int* n_int, double* lo, double* hi, double* mass, int* a, int* b, double* info_d, int* info_i, int* rc) {
  *rc = sc_turnbull(*n, L, R, *has_w ? w : nullptr, *max_iter, *tol, n_int, lo, hi, mass, a, b, info_d, info_i);
}
void SX_par_frailty(int* n, int* p, int* dist, int* aft, int* nk, double* knots, double* time, int* status, double* X, int* cluster, int* C, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_par_frailty(*n, *p, *dist, *aft, *nk, knots, time, status, X, cluster, *C, init, *max_iter, *tol, theta, var, &f, shape, rate);
  put(f, info_d, info_i);
}
void SX_par_frailty2(int* n, int* p, int* dist, int* aft, int* rp_scale, int* nk, double* knots, int* has_entry, double* entry, double* time, int* has_time2, double* time2, int* type, double* X, int* has_w, double* w, int* has_off, double* off, int* nv, double* V, int* vuse, int* cluster, int* C, int* has_init, double* init, int* max_iter, double* tol, double* theta, double* var, double* info_d, int* info_i, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_par_frailty2(*n, *p, *dist, *aft, *rp_scale, *nk, knots, *has_entry ? entry : nullptr, time, *has_time2 ? time2 : nullptr, type, X,
                        *has_w ? w : nullptr, *has_off ? off : nullptr, *nv, *nv ? V : nullptr, *nv ? vuse : nullptr, cluster, *C,
                        *has_init ? init : nullptr, *max_iter, *tol, theta, var, &f, shape, rate);
  put(f, info_d, info_i);
}
void SX_cox_frailty(int* n, int* p, double* time, int* status, double* X, int* has_o, double* offset, int* cluster, int* C, double* init, int* max_iter, double* tol, double* est, double* var, double* info_d, int* info_i, int* K, double* tk, double* hk, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_cox_frailty(*n, *p, time, status, X, *has_o ? offset : nullptr, cluster, *C, init, *max_iter, *tol, est, var, &f, K, tk, hk, shape, rate);
  put(f, info_d, info_i);
}

void SX_fg_frailty(int* n, int* p, double* time, int* code, int* cause, double* X, int* cluster, int* C, double* init, int* max_iter, double* tol, double* est, double* var, double* info_d, int* info_i, int* K, double* tk, double* hk, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_fg_frailty(*n, *p, time, code, *cause, X, cluster, *C, init, *max_iter, *tol, est, var, &f, K, tk, hk, shape, rate);
  put(f, info_d, info_i);
}
void SX_cox_frailty_strata(int* n, int* p, int* has_s, double* start, double* time, int* status, int* has_w, double* weight, double* X, int* has_o, double* offset, int* cluster, int* C, int* strata, int* n_strata, double* init, int* max_iter, double* tol, double* est, double* var, double* info_d, int* info_i, int* K, double* tk, double* hk, int* sk, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_cox_frailty_strata(*n, *p, *has_s ? start : nullptr, time, status, *has_w ? weight : nullptr, X, *has_o ? offset : nullptr, cluster, *C, strata, *n_strata, init, *max_iter, *tol, est, var, &f, K, tk, hk, sk, shape, rate);
  put(f, info_d, info_i);
}
void SX_cox_frailty_ext(int* n, int* p, int* has_s, double* start, double* time, int* status, int* has_w, double* weight, double* X, int* has_o, double* offset, int* cluster, int* C, double* init, int* max_iter, double* tol, double* est, double* var, double* info_d, int* info_i, int* K, double* tk, double* hk, double* shape, double* rate, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_cox_frailty_ext(*n, *p, *has_s ? start : nullptr, time, status, *has_w ? weight : nullptr, X, *has_o ? offset : nullptr, cluster, *C, init, *max_iter, *tol, est, var, &f, K, tk, hk, shape, rate);
  put(f, info_d, info_i);
}

// ---------------- numerical summaries (capi_support.cpp); vector arguments of equal length ----------------
void SX_qnorm(int* n, double* p, double* out) { for (int i = 0; i < *n; ++i) out[i] = sc_qnorm(p[i]); }
void SX_pnorm(int* n, double* x, double* out) { for (int i = 0; i < *n; ++i) out[i] = sc_pnorm(x[i]); }
void SX_pchisq_upper(int* n, double* x, double* df, double* out) { for (int i = 0; i < *n; ++i) out[i] = sc_pchisq_upper(x[i], df[i]); }
void SX_qgamma(int* n, double* p, double* shape, double* rate, double* out) {
  for (int i = 0; i < *n; ++i) out[i] = sc_qgamma(p[i], shape[i], rate[i]);
}
void SX_quantile(int* n, double* x, int* np, double* p, int* type, double* out, int* rc) {
  *rc = sc_quantile(*n, x, *np, p, *type, out);
}
void SX_cif_interval(int* n, double* F, double* se, double* zq, double* lower, double* upper, int* rc) {
  *rc = sc_cif_interval(*n, F, se, *zq, lower, upper);
}
void SX_step_at(int* m, double* t, double* v, int* ns, double* s, double* before, double* out, int* rc) {
  *rc = sc_step_at(*m, t, v, *ns, s, *before, out);
}
void SX_frailty_lrt(double* ll, double* ll0, int* boundary, double* stat, double* p, int* rc) {
  *rc = sc_frailty_lrt(*ll, *ll0, *boundary, stat, p);
}
void SX_frailty_clusters(int* n, int* status, int* has_w, double* weight, int* cluster, int* C, double* shape, double* rate, int* boundary, double* level,
                         double* size, double* events, double* mean, double* lower, double* upper, int* rc) {
  *rc = sc_frailty_clusters(*n, status, *has_w ? weight : nullptr, cluster, *C, shape, rate, *boundary, *level, size, events, mean, lower, upper);
}
void SX_breslow_cumhaz(int* nb, double* bh_time, double* bh_hazard, int* n, int* p, double* X, int* has_o, double* offset, double* beta, int* nt, double* times,
                       double* out, int* rc) {
  *rc = sc_breslow_cumhaz(*nb, bh_time, bh_hazard, *n, *p, X, *has_o ? offset : nullptr, beta, *nt, times, out);
}
void SX_frailty_survival(int* n, int* nt, double* H, double* theta, int* mode, double* shape, double* rate, double* out, int* rc) {
  *rc = sc_frailty_survival(*n, *nt, H, *theta, *mode, shape, rate, out);
}
void SX_na_table(int* m, double* d, double* Y, double* zq, double* H, double* se, double* lower, double* upper, int* rc) {
  *rc = sc_na_table(*m, d, Y, *zq, H, se, lower, upper);
}

void SX_km_limits(int* m, double* S, double* se, double* zq, double* lower, double* upper, int* rc) {
  *rc = sc_km_limits(*m, S, se, *zq, lower, upper);
}
void SX_first_below(int* m, double* t, double* v, double* p, double* out, int* rc) { *rc = sc_first_below(*m, t, v, *p, out); }
void SX_event_counts(int* n, double* time, int* status, int* k, int* has_entry, double* entry, double* et, double* d, double* Y,
                     int* m, int* rc) {
  *rc = sc_event_counts(*n, time, status, *k, *has_entry ? entry : nullptr, et, d, Y, m);
}

void SX_mlogit(int* n, int* p, double* X, int* a, int* K, double* P, int* iterations, int* has_cw, double* cw, int* rc) {
  *rc = sc_mlogit(*n, *p, X, a, *K, P, iterations, *has_cw ? cw : nullptr);
}
void SX_balancing_weights(int* n, int* K, double* P, int* a, int* target, int* focal, double* trim, double* w, double* h, int* has_cw, double* cw, int* rc) {
  *rc = sc_balancing_weights(*n, *K, P, a, *target, *focal, *trim, w, h, *has_cw ? cw : nullptr);
}
void SX_balanced_cif(int* n, int* p, int* K, double* X, double* P, int* arm, double* time, int* status, int* has_entry, double* entry, int* cause, int* target, int* focal,
                     double* w, int* has_cw, double* cw, int* has_cluster, int* cluster, int* nt, double* tt, double* psi, double* se, double* diff_se, double* lratio_se, int* rc) {
  *rc = sc_balanced_cif(*n, *p, *K, *p > 0 ? X : nullptr, P, arm, time, status, *has_entry ? entry : nullptr, *cause, *target, *focal, w, *has_cw ? cw : nullptr,
                        *has_cluster ? cluster : nullptr, *nt, tt, psi, se, diff_se, lratio_se);
}
void SX_group_histogram(int* n, double* x, int* group, int* K, int* has_w, double* w, double* lo, double* hi, int* nb, double* count, int* rc) {
  *rc = sc_group_histogram(*n, x, group, *K, *has_w ? w : nullptr, *lo, *hi, *nb, count);
}
void SX_ipw_weights(int* n, int* K, double* P, int* a, double* trim, double* w, int* has_cw, double* cw, int* rc) {
  *rc = sc_ipw_weights(*n, *K, P, a, *trim, w, *has_cw ? cw : nullptr);
}
void SX_balance(int* n, int* q, double* Xc, int* a, int* K, double* w, double* P, double* before, double* after, double* size,
                double* ess, double* max_weight, double* ps_min, double* ps_max, int* has_cw, double* cw, int* rc) {
  *rc = sc_balance(*n, *q, Xc, a, *K, w, P, before, after, size, ess, max_weight, ps_min, ps_max, *has_cw ? cw : nullptr);
}
void SX_weighted_cif(int* n, double* time, int* status, int* has_entry, double* entry, double* w, int* k, int* nt, double* tt,
                     double* out, int* rc) {
  *rc = sc_weighted_cif(*n, time, status, *has_entry ? entry : nullptr, w, *k, *nt, tt, out);
}
void SX_boot_summary(int* nb, int* m, double* draws, int* finite_only, double* level, double* sd, double* lower, double* upper,
                     int* rc) {
  *rc = sc_boot_summary(*nb, *m, draws, *finite_only, *level, sd, lower, upper);
}
void SX_fg_baseline_influence(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w, double* weights, int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* has_cl, int* cluster, int* n_cluster, int* max_iter, double* tol, int* query, int* m, double* beta, double* zref, double* out_time, int* out_stratum, double* out_cumhaz, double* infl_beta, double* infl_cumhaz, int* rc, int* threads) {
  const bool q = *query != 0;
  *rc = sc_fg_baseline_influence(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr,
                                 *has_o ? offset : nullptr, *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens,
                                 *cens_model ? Z_cens : nullptr, *p_trunc, *p_trunc ? Z_trunc : nullptr, *entry_weights,
                                 *has_cl ? cluster : nullptr, *n_cluster, *max_iter, *tol, m, beta, zref, q ? nullptr : out_time,
                                 out_stratum, out_cumhaz, infl_beta, infl_cumhaz, *threads);
}
void SX_fg_cif_se(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w, double* weights, int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* has_cl, int* cluster, int* n_cluster, int* max_iter, double* tol, int* n_new, double* Xnew, int* has_on, double* offset_new, int* has_sn, int* strata_new, int* nt, double* times, double* out_F, double* out_se, int* rc, int* threads) {
  *rc = sc_fg_cif_se(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                     *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens, *cens_model ? Z_cens : nullptr, *p_trunc,
                     *p_trunc ? Z_trunc : nullptr, *entry_weights, *has_cl ? cluster : nullptr, *n_cluster, *max_iter, *tol, *n_new, Xnew,
                     *has_on ? offset_new : nullptr, *has_sn ? strata_new : nullptr, *nt, times, out_F, out_se, *threads);
}
void SX_cif_grid(int* n_in, double* times_in, double* tau, int* ng, double* out, int* m, int* rc) {
  *rc = sc_cif_grid(*n_in, times_in, *tau, *ng, out, m);
}
void SX_cif_project(int* n_new, int* K, int* T, double* grid, double* tau, double* F, int* nt, double* times, double* out_F, double* out_G, double* out_level, double* out_removed, int* rc) {
  *rc = sc_cif_project(*n_new, *K, *T, grid, *tau, F, *nt, times, out_F, out_G, out_level, out_removed);
}
void SX_cif_coherent(int* K, int* n_cl, int* m, int* p, double* time, int* stratum, double* cumhaz, double* infl_cumhaz, double* infl_beta, double* beta, double* zref, int* n_new, double* Xnew, int* has_off, double* offset_new, int* has_s, int* strata_new, int* nt, double* times, double* tau, int* B, double* gamma, double* level, double* out_F, double* out_se, double* out_G, double* out_lower, double* out_upper, double* out_level, double* out_removed, double* out_kappa, int* rc, int* use_r, double* seed, int* threads) {
  RStream rs(*use_r != 0);
  *rc = sc_cif_coherent(*K, *n_cl, m, p, time, stratum, cumhaz, infl_cumhaz, infl_beta, beta, zref, *n_new, Xnew,
                        *has_off ? offset_new : nullptr, *has_s ? strata_new : nullptr, *nt, times, *tau, *B, u64(*seed), *gamma,
                        *level, out_F, out_se, out_G, out_lower, out_upper, out_level, out_removed, out_kappa, *threads);
}
void SX_resample(int* n, int* B, int* out, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_resample(u64(*seed), *n, *B, out);
}
void SX_stratified_folds(int* n, int* strata, int* folds, int* out, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_stratified_folds(*n, strata, *folds, u64(*seed), out);
}

void SX_tb_surv(int* J, double* lo, double* hi, double* p, int* nt, double* t, int* left, double* est, double* lower,
                double* upper, int* rc) {
  *rc = sc_tb_surv(*J, lo, hi, p, *nt, t, *left, est, lower, upper);
}
void SX_tb_steps(int* J, double* lo, double* hi, double* p, double* time, double* surv, int* m, int* rc) {
  *rc = sc_tb_steps(*J, lo, hi, p, time, surv, m);
}
void SX_tb_quantile(int* m, double* time, double* surv, double* p, double* out, int* rc) { *rc = sc_tb_quantile(*m, time, surv, *p, out); }
void SX_tb_test(int* n, double* L, double* R, int* g, int* G, int* max_iter, double* tol, double* stat, int* df, double* p,
                double* size, double* U, double* sd, int* rc) {
  *rc = sc_tb_test(*n, L, R, g, *G, *max_iter, *tol, stat, df, p, size, U, sd);
}
void SX_tb_bootstrap(int* n, double* L, double* R, int* ng, double* grid, int* B, int* max_iter, double* tol,
                     double* out, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_tb_bootstrap(*n, L, R, *ng, grid, *B, u64(*seed), *max_iter, *tol, out);
}
void SX_grid_boot_limits(int* ng, double* grid, int* B, double* draws, int* nt, double* times, double* level, int* min_n,
                         double* lower, double* upper, int* rc) {
  *rc = sc_grid_boot_limits(*ng, grid, *B, draws, *nt, times, *level, *min_n, lower, upper);
}
void SX_column_limits(int* B, int* m, double* draws, double* level, int* min_n, double* lower, double* upper, int* rc) {
  *rc = sc_column_limits(*B, *m, draws, *level, *min_n, lower, upper);
}
void SX_tb_median_limits(int* ng, double* grid, int* B, double* draws, double* level, double* lower, double* upper, int* rc) {
  *rc = sc_tb_median_limits(*ng, grid, *B, draws, *level, lower, upper);
}
void SX_approx_rows(int* nr, int* nx, double* x, double* Y, int* nout, double* xout, double* out, int* rc) {
  *rc = sc_approx_rows(*nr, *nx, x, Y, *nout, xout, out);
}

void SX_measures(int* n, double* time, int* cause, int* interest, int* nt, double* t, double* risk, int* groups, double* brier,
                 double* brier_null, double* ipa, double* auc, double* calib, int* rc) {
  *rc = sc_measures(*n, time, cause, *interest, *nt, t, risk, *groups, brier, brier_null, ipa, auc, calib);
}
void SX_integrate_grid(int* m, double* grid, double* y, double* out, int* rc) { *rc = sc_integrate_grid(*m, grid, y, out); }
void SX_np_curve(int* n, double* time, int* status, int* cause, int* nt, double* at, double* out, int* rc) {
  *rc = sc_np_curve(*n, time, status, *cause, *nt, at, out);
}

void SX_rank_one_se(int* M, int* folds, double* loss, double* fold_loss, int* rank, double* diff, double* se, int* equivalent,
                    int* rc) {
  *rc = sc_rank_one_se(*M, *folds, loss, fold_loss, rank, diff, se, equivalent);
}

void SX_ph_test(int* n, int* p, double* time, int* status, double* X, double* beta, double* vcov, int* has_w, double* w, int* has_o, double* offset,
                int* has_entry, double* entry, int* has_strata, int* strata, int* efron, int* transform, int* term_of, int* nterm, double* chi_col,
                double* p_col, double* chi_term, double* df_term, double* p_term, double* chi_glob, double* p_glob, int* nd, int* rows,
                double* ev_time, double* g, double* scaled, int* rc) {
  *rc = sc_ph_test(*n, *p, time, status, X, beta, vcov, *has_w ? w : nullptr, *has_o ? offset : nullptr, *has_entry ? entry : nullptr,
                   *has_strata ? strata : nullptr, *efron, *transform, term_of, *nterm, chi_col, p_col, chi_term, df_term, p_term, chi_glob,
                   p_glob, nd, rows, ev_time, g, scaled);
}

void SX_fg_psh_test(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w,
                    double* weights, int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model,
                    int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* has_cl, int* cluster,
                    int* n_cluster, int* max_iter, double* tol, double* beta, int* transform, int* term_of, int* nterm, double* chi_col,
                    double* p_col, double* chi_term, double* df_term, double* p_term, double* chi_glob, double* p_glob, int* nd,
                    int* rows, double* ev_time, double* g, double* resid, int* rc) {
  *rc = sc_fg_psh_test(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr,
                       *has_o ? offset : nullptr, *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens,
                       *cens_model ? Z_cens : nullptr, *p_trunc, *p_trunc ? Z_trunc : nullptr, *entry_weights,
                       *has_cl ? cluster : nullptr, *n_cluster, *max_iter, *tol, beta, *transform, term_of, *nterm, chi_col, p_col,
                       chi_term, df_term, p_term, chi_glob, p_glob, nd, rows, ev_time, g, resid);
}

void SX_p_adjust_holm(int* n, double* p, double* out, int* rc) { *rc = sc_p_adjust_holm(*n, p, out); }

void SX_te_split_size(int* n, double* start, double* stop, int* m, double* et, double* out, int* rc) {
  *rc = sc_te_split_size(*n, start, stop, *m, et, out);
}
void SX_te_split(int* n, double* start, double* stop, int* status, int* m, double* et, int* cap, int* idx, double* s0, double* s1,
                 int* st, int* nrow, int* rc) {
  *rc = sc_te_split(*n, start, stop, status, *m, et, *cap, idx, s0, s1, st, nrow);
}
void SX_te_basis(int* form, int* nt, double* t, double* tmin, double* tm, int* nbreak, double* breaks, int* nknot, double* knots,
                 double* bl, double* br, double* out, int* rc) {
  *rc = sc_te_basis(*form, *nt, t, *tmin, *tm, *nbreak, breaks, *nknot, knots, *bl, *br, out);
}
void SX_te_effect(int* nt, int* q, double* B, int* P, double* b, double* V, int* ix, double* zq, double* est, double* se, double* hr,
                  double* lower, double* upper, double* p, int* rc) {
  *rc = sc_te_effect(*nt, *q, B, *P, b, V, ix, *zq, est, se, hr, lower, upper, p);
}
void SX_cum_predict(int* mode, int* nr, int* m, double* tj, int* K, double* dH, int* cause, int* product_limit, int* nt, double* times,
                    double* out, int* capped, int* rc) {
  *rc = sc_cum_predict(*mode, *nr, *m, tj, *K, dH, *cause, *product_limit, *nt, times, out, capped);
}


void SX_fg_expand(int* n, double* time, int* status, int* has_entry, double* entry, int* cause, int* cap, int* id, double* start,
                  double* stop, int* st, double* w, int* nrow, int* rc) {
  *rc = sc_fg_expand(*n, time, status, *has_entry ? entry : nullptr, *cause, *cap, id, start, stop, st, w, nrow);
}
void SX_fg_expand_ext(int* n, double* time, int* status, int* has_entry, double* entry, int* cause, int* has_w, double* weights, int* has_g,
                      int* group, int* n_group, int* entry_weights, int* has_s, int* strata, int* p_cens, double* Z_cens, int* p_trunc,
                      double* Z_trunc, int* max_iter, double* tol, int* cap, int* id, double* start, double* stop, int* st, double* w,
                      int* nrow, int* rc) {
  *rc = sc_fg_expand_ext(*n, time, status, *has_entry ? entry : nullptr, *cause, *has_w ? weights : nullptr, *has_g ? group : nullptr,
                         *n_group, *entry_weights, *has_s ? strata : nullptr, *p_cens, *p_cens > 0 ? Z_cens : nullptr, *p_trunc,
                         *p_trunc > 0 ? Z_trunc : nullptr, *max_iter, *tol, *cap, id, start, stop, st, w, nrow);
}
void SX_fg_tv_var(int* n, int* p0, double* X, double* time, int* status, int* has_entry, double* entry, int* cause, int* has_w, double* weights,
                  int* has_o, double* offset, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* P, int* src, int* m, double* tj,
                  double* mult, double* theta, double* Vinv, int* has_cl, int* cluster, int* n_cluster, int* max_iter, double* tol, double* var,
                  int* has_i, double* infl, int* rc) {
  *rc = sc_fg_tv_var(*n, *p0, X, time, status, *has_entry ? entry : nullptr, *cause, *has_w ? weights : nullptr, *has_o ? offset : nullptr, *p_cens,
                     Z_cens, *p_trunc, *p_trunc > 0 ? Z_trunc : nullptr, *P, src, *m, tj, mult, theta, Vinv, *has_cl ? cluster : nullptr,
                     *n_cluster, *max_iter, *tol, var, *has_i ? infl : nullptr);
}
void SX_fg_fit(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w, double* weights,
               int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* has_cl,
               int* cluster, int* n_cluster, int* max_iter, double* tol, double* beta, double* var_model, double* var_robust, int* has_va, double* var_analytic,
               int* has_if, double* infl, double* cens_beta, double* cens_var, double* trunc_beta, double* trunc_var, double* trunc_weight, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_fg_fit(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                  *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens, *cens_model ? Z_cens : nullptr, *p_trunc, *p_trunc ? Z_trunc : nullptr, *entry_weights,
                  *has_cl ? cluster : nullptr, *n_cluster, *max_iter, *tol, beta, var_model, var_robust, *has_va ? var_analytic : nullptr,
                  *has_if ? infl : nullptr, *cens_model ? cens_beta : nullptr, *cens_model ? cens_var : nullptr, *p_trunc ? trunc_beta : nullptr, *p_trunc ? trunc_var : nullptr, trunc_weight, &f);
  put(f, info_d, info_i);
}
void SX_fg_fit_baseline(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w, double* weights,
                        int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights,
                        double* beta, double* out_time, double* out_cumhaz, int* out_strata, int* m, int* rc) {
  *rc = sc_fg_fit_baseline(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                           *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens, *cens_model ? Z_cens : nullptr, *p_trunc, *p_trunc ? Z_trunc : nullptr, *entry_weights, beta, nullptr, out_time, out_cumhaz,
                           out_strata, m);
}
void SX_fg_path(int* n, int* p, int* has_entry, double* entry, double* time, int* status, int* cause, double* X, int* has_w, double* weights, int* has_o, double* offset, int* has_s, int* strata, int* has_g, int* group, int* cens_model, int* p_cens, double* Z_cens, int* p_trunc, double* Z_trunc, int* entry_weights, int* penalty, double* alpha, double* gamma, int* has_fac, double* factor, int* standardize, int* nlambda, int* has_lin, double* lambda_in, double* ratio, double* nu, int* nfold, int* foldid, int* max_iter, double* tol, int* trace_df, double* lambda, double* beta, double* se, double* loglik, double* df, int* iter, int* converged, double* kkt, int* convex, double* bic, double* cv, double* cvse, double* pen_weight, double* init_out, int* selected, int* bad_col, int* nevent, int* rc) {
  *rc = sc_fg_path(*n, *p, *has_entry ? entry : nullptr, time, status, *cause, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                   *has_s ? strata : nullptr, *has_g ? group : nullptr, *cens_model, *p_cens, *cens_model ? Z_cens : nullptr, *p_trunc,
                   *p_trunc ? Z_trunc : nullptr, *entry_weights, *penalty, *alpha, *gamma, *has_fac ? factor : nullptr, *standardize,
                   *nlambda, *has_lin ? lambda_in : nullptr, *ratio, nullptr, *nu, *nfold, *nfold ? foldid : nullptr, *max_iter, *tol, *trace_df,
                   lambda, beta, se, loglik, df, iter, converged, kkt, convex, bic, cv, cvse, pen_weight, init_out, selected, bad_col, nevent);
}
void SX_binreg_fit(int* n, int* p, double* time, int* status, int* cause, double* tau, int* link, double* X, int* has_w, double* weights,
                   int* has_o, double* offset, int* has_g, int* group, int* p_cens, double* Z_cens, int* has_cl, int* cluster, int* n_cluster,
                   int* max_iter, double* tol, double* beta, double* var_robust, int* has_va, double* var_analytic, int* has_if, double* infl,
                   double* cens_beta, double* cens_var, double* ipcw, double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_binreg_fit(*n, *p, time, status, *cause, *tau, *link, X, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                      *has_g ? group : nullptr, *p_cens, *p_cens ? Z_cens : nullptr, *has_cl ? cluster : nullptr, *n_cluster, *max_iter,
                      *tol, beta, var_robust, *has_va ? var_analytic : nullptr, *has_if ? infl : nullptr, *p_cens ? cens_beta : nullptr,
                      *p_cens ? cens_var : nullptr, ipcw, &f);
  put(f, info_d, info_i);
}
void SX_binjoint_fit(int* n, int* J, int* L, int* M, int* constant, int* effect, double* time, int* status, int* level, double* times, int* pe,
                     double* E, int* q, double* Z, int* has_w, double* weights, int* has_g, int* group, int* p_cens, double* Z_cens, int* has_cl,
                     int* cluster, int* n_cluster, int* max_iter, double* tol, int* threads, double* coef, double* var_robust, double* var_analytic,
                     int* has_if, double* infl, double* cens_beta, double* cens_var, double* ipcw, int* n_events, double* const_test, double* info_d,
                     int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_binjoint_fit(*n, *J, *L, *M, *constant, effect, time, status, level, times, *pe, E, *q, Z, *has_w ? weights : nullptr,
                        *has_g ? group : nullptr, *p_cens, *p_cens ? Z_cens : nullptr, *has_cl ? cluster : nullptr, *n_cluster, *max_iter, *tol, *threads,
                        coef, var_robust, var_analytic, *has_if ? infl : nullptr, *p_cens ? cens_beta : nullptr, *p_cens ? cens_var : nullptr,
                        ipcw, n_events, const_test, &f);
  put(f, info_d, info_i);
}
void SX_binjoint_predict(int* n, int* J, int* L, int* M, int* constant, int* effect, int* level, int* pe, double* E, int* q, double* Z, double* coef,
                         int* has_v, double* V, double* risk, double* se, int* rc) {
  *rc = sc_binjoint_predict(*n, *J, *L, *M, *constant, effect, level, *pe, E, *q, Z, coef, *has_v ? V : nullptr, risk, *has_v ? se : nullptr);
}
void SX_binreg_standard(int* n, int* p, int* K, int* link, double* X, int* has_o, double* offset, int* has_h, double* h, double* beta, int* m,
                        int* has_infl, double* infl, int* has_cl, int* cluster, double* psi, double* se, double* diff_se, double* lratio_se, int* rc) {
  *rc = sc_binreg_standard(*n, *p, *K, *link, X, *has_o ? offset : nullptr, *has_h ? h : nullptr, beta, *m, *has_infl ? infl : nullptr,
                           *has_cl ? cluster : nullptr, psi, se, diff_se, lratio_se);
}
void SX_binjoint_standard(int* n, int* J, int* L, int* M, int* constant, int* effect, int* K, int* level, int* pe, double* E, int* q, double* Z,
                          int* has_h, double* h, double* coef, int* m, int* has_infl, double* infl, int* has_cl, int* cluster, double* psi,
                          double* se, double* diff_se, double* lratio_se, int* rc) {
  *rc = sc_binjoint_standard(*n, *J, *L, *M, *constant, effect, *K, level, *pe, E, *q, Z, *has_h ? h : nullptr, coef, *m,
                             *has_infl ? infl : nullptr, *has_cl ? cluster : nullptr, psi, se, diff_se, lratio_se);
}
void SX_pseudo_obs(int* n, double* time, int* status, int* K, int* cause, int* type, int* nt, double* times, double* theta, double* est, int* rc) {
  *rc = sc_pseudo_obs(*n, time, status, *K, *cause, *type, *nt, times, theta, est);
}
void SX_pseudo_gee(int* N, int* p, double* y, double* X, int* link, int* has_w, double* weights, int* has_o, double* offset, int* has_cl,
                   int* cluster, int* n_cluster, int* max_iter, double* tol, double* beta, double* var_robust, double* var_model,
                   double* info_d, int* info_i, int* rc) {
  sc_fit_info f = sc_fit_info();
  *rc = sc_pseudo_gee(*N, *p, y, X, *link, *has_w ? weights : nullptr, *has_o ? offset : nullptr, *has_cl ? cluster : nullptr, *n_cluster,
                      *max_iter, *tol, beta, var_robust, var_model, &f);
  put(f, info_d, info_i);
}
void SX_pseudo_var_corrected(int* n, double* time, int* status, int* K, int* cause, int* type, int* nt, double* times, int* p, double* X, double* beta,
                             int* link, int* has_w, double* weights, int* has_o, double* offset, int* has_cl, int* cluster, int* n_cluster, double* var, int* rc) {
  *rc = sc_pseudo_var_corrected(*n, time, status, *K, *cause, *type, *nt, times, *p, X, beta, *link, *has_w ? weights : nullptr, *has_o ? offset : nullptr,
                                *has_cl ? cluster : nullptr, *n_cluster, var);
}
void SX_timefix(int* n, double* v, double* tol, int* changed, int* rc) { *rc = sc_timefix(*n, v, *tol, changed); }
void SX_sandwich(int* n, int* p, double* U, int* has_cl, int* cl, int* nc, double* V, double* out, int* rc) {
  *rc = sc_sandwich(*n, *p, U, *has_cl ? cl : nullptr, *nc, V, out);
}


void SX_par_residuals(int* dist, int* aft, int* nk, double* knots, int* p, double* theta, int* n, double* X, double* time,
                      int* has_entry, double* entry, int* status, int* type, double* out, int* rc) {
  *rc = sc_par_residuals(*dist, *aft, *nk, knots, *p, theta, *n, X, time, *has_entry ? entry : nullptr, status, *type, out);
}
void SX_cure_residuals(int* dist, int* aft, int* nk, double* knots, int* pl, int* pc, int* mixture, double* theta, int* n,
                       double* Xl, double* Xc, double* time, int* has_entry, double* entry, int* status, int* type, double* out, int* rc) {
  *rc = sc_cure_residuals(*dist, *aft, *nk, knots, *pl, *pc, *mixture, theta, *n, Xl, Xc, time, *has_entry ? entry : nullptr, status,
                          *type, out);
}


void SX_cov_complete(int* nb, int* p, double* X, double* out, int* nok, int* rc) { *rc = sc_cov_complete(*nb, *p, X, out, nok); }


void SX_ns_smooth(int* n, double* x, double* y, int* df, int* ng, double* grid, double* z, double* fit, double* lower, double* upper,
                  int* rc) {
  *rc = sc_ns_smooth(*n, x, y, *df, *ng, grid, *z, fit, lower, upper);
}


void SX_center_covariates(int* n, int* p, double* X, int* nb, double* betas, int* m, double* Xnew, double* out_X, double* out_new, int* shifted, int* rc) {
  *rc = sc_center_covariates(*n, *p, X, *nb, betas, *m, Xnew, out_X, out_new, shifted);
}
void SX_limit_predictors(int* K, int* nr, double* lp, int* rc) { *rc = sc_limit_predictors(*K, *nr, lp); }
void SX_subdist_cif(int* nr, int* p, double* X, int* has_o, double* offset, double* beta, int* nt, double* H, double* out, int* rc) {
  *rc = sc_subdist_cif(*nr, *p, X, *has_o ? offset : nullptr, beta, *nt, H, out);
}
void SX_log_limits(int* n, double* est, double* se, double* z, double* lower, double* upper, int* rc) {
  *rc = sc_log_limits(*n, est, se, *z, lower, upper);
}


void SX_elementwise(int* code, int* n, double* x, int* has_y, double* y, double* out, int* rc) {
  *rc = sc_elementwise(*code, *n, x, *has_y ? y : nullptr, out);
}
void SX_reduce(int* code, int* n, double* x, int* na_rm, double* out, int* rc) { *rc = sc_reduce(*code, *n, x, *na_rm, out); }
void SX_count_at_risk(int* n, double* x, int* nt, double* t, double* out, int* rc) { *rc = sc_count_at_risk(*n, x, *nt, t, out); }
void SX_which_extreme(int* n, double* x, int* want_max, int* out, int* rc) { *rc = sc_which_extreme(*n, x, *want_max, out); }
void SX_landmark_select(int* n, int* has_e, double* entry, double* time, int* status, double* s, double* horizon, int* idx, double* ot, int* os, int* m, int* rc) {
  *rc = sc_landmark_select(*n, *has_e ? entry : nullptr, time, status, *s, *horizon, idx, ot, os, m);
}
void SX_landmark_stack(int* n, int* has_e, double* entry, double* time, int* status, int* nlm, double* landmarks, double* horizon, int* idx, int* lm,
                       double* oe, double* ot, int* os, int* m, int* rc) {
  *rc = sc_landmark_stack(*n, *has_e ? entry : nullptr, time, status, *nlm, landmarks, *horizon, idx, lm, oe, ot, os, m);
}
void SX_locf_rows(int* n, int* id, double* rtime, int* nid, int* nq, int* q_id, double* q_time, int* out_row, int* rc) {
  *rc = sc_locf_rows(*n, id, rtime, *nid, *nq, q_id, q_time, out_row);
}
void SX_means(int* nr, int* nc, double* M, int* by_row, int* na_rm, double* out, int* rc) { *rc = sc_means(*nr, *nc, M, *by_row, *na_rm, out); }
void SX_group_means(int* n, int* g, double* x, int* G, double* out, int* rc) { *rc = sc_group_means(*n, g, x, *G, out); }
void SX_cumsum_rows(int* nr, int* nc, double* M, double* cap, double* out, int* rc) { *rc = sc_cumsum_rows(*nr, *nc, M, *cap, out); }
void SX_linpred(int* nr, int* p, double* X, int* has_o, double* offset, double* beta, double* out, int* rc) { *rc = sc_linpred(*nr, *p, X, *has_o ? offset : nullptr, beta, out); }
void SX_ph_predict(int* mode, int* nr, int* p, double* X, int* has_o, double* offset, double* beta, int* nt, double* H, int* by_row, double* out, int* rc) {
  *rc = sc_ph_predict(*mode, *nr, *p, X, *has_o ? offset : nullptr, beta, *nt, H, *by_row, out);
}
void SX_np_curve_inc(int* m, double* d, double* Y, int* mode, double* out, int* rc) { *rc = sc_np_curve_inc(*m, d, Y, *mode, out); }
void SX_info_criteria(int* n, double* ll, double* k, int* has_nobs, double* nobs, double* aic, double* bic, int* rc) {
  *rc = sc_info_criteria(*n, ll, k, *has_nobs ? nobs : nullptr, aic, bic);
}
void SX_lr_test(int* n, double* ll1, double* ll0, double* df, double* stat, double* p, int* rc) { *rc = sc_lr_test(*n, ll1, ll0, df, stat, p); }
void SX_wald_table(int* n, double* est, double* se, double* z, int* expo, double* lo, double* hi, double* zs, double* p, double* eest,
                   double* elo, double* ehi, int* rc) {
  *rc = sc_wald_table(*n, est, se, *z, expo, lo, hi, zs, p, eest, elo, ehi);
}
void SX_se_diag(int* p, double* V, double* out, int* rc) { *rc = sc_se_diag(*p, V, out); }
void SX_dfbeta(int* n, int* p, double* U, double* V, int* scaled, double* out, int* rc) { *rc = sc_dfbeta(*n, *p, U, V, *scaled, out); }
void SX_scaled_schoenfeld(int* nd, int* p, double* S, double* V, double* beta, double* out, int* rc) {
  *rc = sc_scaled_schoenfeld(*nd, *p, S, V, beta, out);
}
void SX_hazard_residuals(int* n, double* H, int* status, int* type, double* out, int* rc) { *rc = sc_hazard_residuals(*n, H, status, *type, out); }


void SX_grid(int* kind, double* from, double* to, double* by, int* n, int* cap, double* out, int* m, int* rc) {
  *rc = sc_grid(*kind, *from, *to, *by, *n, *cap, out, m);
}


void SX_hazard_increments(int* nb, double* btime, double* bcum, int* bstr, int* nr, int* rstr, int* m, double* tj, double* LP,
                          int* lp_by_time, double* out, int* rc) {
  *rc = sc_hazard_increments(*nb, btime, bcum, bstr, *nr, rstr, *m, tj, LP, *lp_by_time, out);
}


void SX_far_columns(int* n, int* p, double* X, int* is_far, int* rc) { *rc = sc_far_columns(*n, *p, X, is_far); }
void SX_collinear(int* n, int* p, double* X, int* strata, int* S, double* tol, int* out, int* ndep, int* rc) { *rc = sc_collinear_strata(*n, *p, X, strata, *S, *tol, out, ndep); }

}  // extern "C"

void SX_assess(int* n, double* time, int* cause, int* interest, int* nt, double* times, int* M, double* risk, int* groups, double* z, double* out, int* ref, int* has_w, double* W, int* mask, int* has_cw, double* cw, int* has_cl, int* cl, int* cens_type, int* cens_p, double* cens_X, int* has_cs, int* cens_strata, int* rc) {
  *rc = sc_assess(*n, time, cause, *interest, *nt, times, *M, risk, *groups, *z, out, ref, *has_w ? W : nullptr, *mask, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr, *cens_type, *cens_p, *cens_type >= 3 ? cens_X : nullptr, *has_cs ? cens_strata : nullptr);
}
void SX_assess_integrated(int* n, double* time, int* cause, int* interest, int* nt, double* times, int* M, double* risk, double* z, double* out, int* ref, int* has_w, double* W, int* has_cw, double* cw, int* has_cl, int* cl, int* cens_type, int* cens_p, double* cens_X, int* has_cs, int* cens_strata, int* rc) {
  *rc = sc_assess_integrated(*n, time, cause, *interest, *nt, times, *M, risk, *z, out, ref, *has_w ? W : nullptr, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr, *cens_type, *cens_p, *cens_type >= 3 ? cens_X : nullptr, *has_cs ? cens_strata : nullptr);
}
void SX_roc_cd(int* n, double* time, int* cause, int* interest, int* M, double* pred, int* nt, double* times, int* estimator, double* span, int* controls, int* has_w, double* W, int* has_cw, double* cw, int* has_cl, int* cl, int* cens_type, int* cens_p, double* cens_X, int* has_s, int* cens_strata, int* m, double* thr, double* sens, double* spec, double* ppv, double* npv, double* auc, double* cov, int* has_aif, double* aif, int* rc) {
  *rc = sc_roc_cd(*n, time, cause, *interest, *M, pred, *nt, times, *estimator, *span, *controls, *has_w ? W : nullptr, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr, *cens_type, *cens_p, *cens_p > 0 ? cens_X : nullptr, *has_s ? cens_strata : nullptr, m, thr, sens, spec, ppv, npv, auc, cov, *has_aif ? aif : nullptr);
}
void SX_roc_simband(int* n, int* M, int* nt, double* aif, int* has_cl, int* cl, double* auc, double* level, int* B, double* lower, double* upper, double* crit, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_roc_simband(*n, *M, *nt, aif, *has_cl ? cl : nullptr, auc, *level, *B, u64(*seed), lower, upper, crit);
}
void SX_roc_venkatraman(int* n1, int* y1, double* x1, int* n2, int* y2, double* x2, int* paired, int* exchange, int* B, double* stat, double* p, int* has_perm, double* perm, int* rc, int* use_r, double* seed) {
  RStream rs(*use_r != 0);
  *rc = sc_roc_venkatraman(*n1, y1, x1, *n2, y2, x2, *paired, *exchange, *B, u64(*seed), stat, p, *has_perm ? perm : nullptr);
}
void SX_roc_pairs(int* n, int* c, int* y, int* ncol, double* P, int* has_cw, double* cw, int* m, double* sens, double* spec, int* rc) {
  *rc = sc_roc_pairs(*n, *c, y, *ncol, P, *has_cw ? cw : nullptr, m, sens, spec);
}
void SX_roc_multiclass(int* n, int* c, int* y, int* ncol, double* P, int* has_cw, double* cw, double* a, double* M, int* rc) {
  *rc = sc_roc_multiclass(*n, *c, y, *ncol, P, *has_cw ? cw : nullptr, a, M);
}
void SX_roc_power(int* design, int* method, int* index, int* solve, double* par, int* npar, double* out, int* rc) {
  *rc = sc_roc_power(*design, *method, *index, *solve, par, *npar, out);
}
void SX_roc_cutpoint(int* n, int* y, double* x, int* method, double* out, int* rc) {
  *rc = sc_roc_cutpoint(*n, y, x, *method, out);
}
void SX_roc_pmin_adjust(double* chi2, double* eps, double* p, int* rc) {
  *rc = sc_roc_pmin_adjust(*chi2, *eps, p);
}
void SX_rocreg_induced(int* n, int* y, double* x, int* p, double* Z, int* errors, int* nz, double* Znew, int* ng, double* fpr, double* beta, double* sigma, double* sens, double* auc, double* ab, int* rc) {
  *rc = sc_rocreg_induced(*n, y, x, *p, Z, *errors, *nz, Znew, *ng, fpr, beta, sigma, sens, auc, ab);
}
void SX_roc_adjusted(int* n, int* y, double* x, int* p, double* Z, int* has_strata, int* strata, int* method, int* ng, double* fpr, double* sens, double* auc, int* has_pl, double* placement, int* rc) {
  *rc = sc_roc_adjusted(*n, y, x, *p, Z, *has_strata ? strata : nullptr, *method, *ng, fpr, sens, auc, *has_pl ? placement : nullptr);
}
void SX_rocreg_glm(int* n, int* y, double* x, int* p, double* Z, int* errors, int* link, int* nt, double* t, int* nz, double* Znew, int* ng, double* fpr, double* coef, double* sens, double* auc, int* iter, int* rc) {
  *rc = sc_rocreg_glm(*n, y, x, *p, Z, *errors, *link, *nt, t, *nz, Znew, *ng, fpr, coef, sens, auc, iter);
}
void SX_rocreg_surv(int* n, double* time, int* status, double* x, int* q, double* X, int* definition, int* nt, double* times, int* nz, double* Xnew, int* ng, double* fpr, double* beta, double* alpha, double* sens, double* auc, int* rc) {
  *rc = sc_rocreg_surv(*n, time, status, x, *q, X, *definition, *nt, times, *nz, Xnew, *ng, fpr, beta, alpha, sens, auc);
}
void SX_roc_binary(int* n, int* y, int* M, double* pred, int* has_cw, double* cw, int* has_cl, int* cl, int* m, double* thr, double* sens, double* spec, double* auc, double* cov, int* rc) {
  *rc = sc_roc_binary(*n, y, *M, pred, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr, m, thr, sens, spec, auc, cov);
}
void SX_roc_id(int* n, int* has_entry, double* entry, double* time, int* cause, int* interest, int* M, double* pred, int* has_cw, double* cw, int* method, double* span, double* tau, int* nt, double* times, int* m, double* thr, double* sens, double* spec, double* auc, double* gamma, int* ne, double* etime, double* eauc, double* egamma, double* conc, int* rc) {
  *rc = sc_roc_id(*n, *has_entry ? entry : nullptr, time, cause, *interest, *M, pred, *has_cw ? cw : nullptr, *method, *span, *tau, *nt, times, m, thr, sens, spec, auc, gamma, ne, etime, *ne < 0 ? nullptr : eauc, egamma, conc);   // ne < 0 on entry: no values at the event times
}
void SX_roc_static(int* n, double* time, int* status, int* M, double* pred, int* has_cw, double* cw, int* link, int* basis, int* degree, double* rho, double* trim, double* tau, int* nt, double* times, int* m, double* thr, double* sens, double* spec, double* auc, int* ne, double* etime, double* eauc, double* coef, double* base, int* rc) {
  *rc = sc_roc_static(*n, time, status, *M, pred, *has_cw ? cw : nullptr, *link, *basis, *degree, *rho, *trim, *tau, *nt, times, m, thr, sens, spec, auc, ne, etime, *ne < 0 ? nullptr : eauc, coef, base);
}
void SX_roc_contrast(int* M, double* auc, double* cov, double* z, double* ci, double* cmp, int* rc) {
  *rc = sc_roc_contrast(*M, auc, cov, *z, ci, cmp);
}
void SX_roc_cutoff(int* m, double* sens, double* spec, int* criterion, double* params, int* index, double* value, int* rc) {
  *rc = sc_roc_cutoff(*m, sens, spec, *criterion, params, index, value);
}
void SX_roc_at_spec(int* m, double* sens, double* spec, int* ng, double* grid, double* out, int* rc) {
  *rc = sc_roc_at_spec(*m, sens, spec, *ng, grid, out);
}
void SX_dstat(int* n, double* time, int* status, double* pi, int* ties, double* level, double* out, int* rc) {
  *rc = sc_dstat(*n, time, status, pi, *ties, *level, out);
}
void SX_roc_at(int* m, double* thr, double* sens, double* spec, double* ppv, double* npv, int* nq, double* q, double* out, int* rc) {
  *rc = sc_roc_at(*m, thr, sens, spec, ppv, npv, *nq, q, out);
}
void SX_roc_smooth(int* n, int* y, double* x, int* method, double* adjust, double* level, int* maxpts, int* m, double* thr, double* sens, double* spec, double* ppv, double* npv, double* par, int* rc) {
  *rc = sc_roc_smooth(*n, y, x, *method, *adjust, *level, *maxpts, m, thr, sens, spec, ppv, npv, par);
}
void SX_roc_kernel_band(int* n, int* y, double* x, double* adjust, double* level, int* np, double* fpr, double* sens, double* lower, double* upper, int* rc) {
  *rc = sc_roc_kernel_band(*n, y, x, *adjust, *level, *np, fpr, sens, lower, upper);
}
void SX_roc_kernel_points(int* n, int* y, double* x, double* adjust, double* level, int* nt, double* thresholds, double* out, int* rc) {
  *rc = sc_roc_kernel_points(*n, y, x, *adjust, *level, *nt, thresholds, out);
}
void SX_roc_kernel_partial(int* n, int* y, double* x, double* adjust, double* level, int* focus, double* lo, double* hi, double* area, double* out, int* rc) {
  *rc = sc_roc_kernel_partial(*n, y, x, *adjust, *level, *focus, *lo, *hi, *area, out);
}
void SX_roc_partial(int* m, double* sens, double* spec, int* focus, double* lo, double* hi, double* out, int* rc) {
  *rc = sc_roc_partial(*m, sens, spec, *focus, *lo, *hi, out);
}
void SX_concordance(int* n, double* time, int* cause, int* interest, double* risk, double* tau, int* uno, double* z, double* out, double* dfbeta, int* has_g, double* gown, int* has_cw, double* cw, int* has_cl, int* cl, int* rc) {
  *rc = sc_concordance(*n, time, cause, *interest, risk, *tau, *uno, *z, out, dfbeta, *has_g ? gown : nullptr, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr);
}
void SX_ipcw_weights(int* n, double* time, int* cause, int* type, int* p, double* X, int* has_s, int* strata, int* nt, double* times, double* W, double* gown, int* has_cw, double* cw, int* rc) {
  *rc = sc_ipcw_weights(*n, time, cause, *type, *p, *p > 0 ? X : nullptr, *has_s ? strata : nullptr, *nt, times, W, gown, *has_cw ? cw : nullptr);
}
void SX_mean_curve(int* m, double* grid, double* y, double* out, int* rc) {
  *rc = sc_mean_curve(*m, grid, y, out);
}
void SX_net_benefit(int* n, double* time, int* cause, int* interest, double* pred, double* t, int* m, double* thr, double* nb, double* nb_all, int* has_cw, double* cw, int* rc) {
  *rc = sc_net_benefit(*n, time, cause, *interest, pred, *t, *m, thr, nb, nb_all, *has_cw ? cw : nullptr);
}
void SX_pseudo_calibration(int* n, double* time, int* cause, int* interest, double* pred, double* t, double* bandwidth, double* observed, double* pseudo, double* out, int* ngrid, double* grid, double* grid_obs, int* rc) {
  *rc = sc_pseudo_calibration(*n, time, cause, *interest, pred, *t, *bandwidth, observed, pseudo, out, *ngrid, *ngrid > 0 ? grid : nullptr, *ngrid > 0 ? grid_obs : nullptr);
}
void SX_binary_calibration(int* n, int* y, double* pred, double* z, int* has_cw, double* cw, int* has_cl, int* cl, double* observed, double* out, int* ngrid, double* grid, double* grid_obs, int* rc) {
  *rc = sc_binary_calibration(*n, y, pred, *z, *has_cw ? cw : nullptr, *has_cl ? cl : nullptr, observed, out, *ngrid, *ngrid > 0 ? grid : nullptr, *ngrid > 0 ? grid_obs : nullptr);
}
void SX_smooth_calibration(int* n, double* time, int* cause, int* interest, double* pred, double* t, double* observed, double* out, int* has_cw, double* cw, int* ngrid, double* grid, double* grid_obs, int* rc) {
  *rc = sc_smooth_calibration(*n, time, cause, *interest, pred, *t, observed, out, *has_cw ? cw : nullptr, *ngrid, *ngrid > 0 ? grid : nullptr, *ngrid > 0 ? grid_obs : nullptr);
}
// sample size and power (R8b)
void SX_gs_spend(int* family, double* par, double* alpha, int* k, double* t, double* out, int* rc) { *rc = sc_gs_spend(*family, *par, *alpha, *k, t, out); }
void SX_gs_probs(int* k, double* info, double* a, double* b, int* has_in, double* ia, double* ib, double* theta, int* r, double* up, double* lo, double* inner, int* rc) {
  *rc = sc_gs_probs(*k, info, a, b, *has_in ? ia : nullptr, *has_in ? ib : nullptr, *theta, *r, up, lo, inner);
}
void SX_gs_bounds_spend(int* k, double* info, int* mode, double* cum_spend, int* r, double* b, double* a, int* rc) { *rc = sc_gs_bounds_spend(*k, info, *mode, cum_spend, *r, b, a); }
void SX_gs_bounds_beta(int* k, double* info, int* mode, double* theta, double* cum_alpha, double* cum_beta, int* r, double* b, double* a, int* kend, int* rc) {
  *rc = sc_gs_bounds_beta(*k, info, *mode, *theta, cum_alpha, cum_beta, *r, b, a, kend);
}
void SX_gs_imax(int* k, double* frac, int* mode, double* theta, double* cum_alpha, double* cum_beta, int* r, double* out_info, int* rc) {
  *rc = sc_gs_imax(*k, frac, *mode, *theta, cum_alpha, cum_beta, *r, out_info);
}
void SX_gs_info_events(int* k, double* x, double* q, int* to_info, double* out, int* rc) { *rc = sc_gs_info_events(*k, x, *q, *to_info, out); }
void SX_gs_survival(int* mode, int* k, double* x, int* m, double* cut, double* haz, int* has_loss, double* loss, double* hr, double* q, double* a, double* f, int* integ, double* n_total, double* out_events, double* out_times, double* out_enrolled, double* out_n, int* rc) {
  *rc = sc_gs_survival(*mode, *k, x, *m, cut, haz, *has_loss ? loss : nullptr, *hr, *q, *a, *f, *integ, *n_total, out_events, out_times, out_enrolled, out_n);
}
void SX_gs_expected(int* k, double* info, double* a, double* b, int* has_in, double* ia, double* ib, double* theta, int* r, int* nq, double* qty, double* out_exp, double* out_pstop, int* rc) {
  *rc = sc_gs_expected(*k, info, a, b, *has_in ? ia : nullptr, *has_in ? ib : nullptr, *theta, *r, *nq, qty, out_exp, out_pstop);
}
void SX_gs_scales(int* k, double* info, double* z, double* null_log_hr, double* out_p, double* out_hr, int* rc) { *rc = sc_gs_scales(*k, info, z, *null_log_hr, out_p, out_hr); }
void SX_gs_stagewise(int* t, double* info, double* a, double* b, double* z, double* level, int* r, double* out, int* rc) { *rc = sc_gs_stagewise(*t, info, a, b, *z, *level, *r, out); }
void SX_gs_rci(int* j, int* at, double* info, int* kind, int* family, double* par, double* frac, double* shape, int* free_k, double* alpha, double* z, int* r, double* out, int* rc) { *rc = sc_gs_rci(*j, *at, info, *kind, *family, *par, frac, shape, free_k, *alpha, *z, *r, out); }
void SX_gs_condpower(int* n, double* info_k, double* z, double* info_final, double* crit, int* sides, int* kind, double* theta, double* out, int* rc) { *rc = sc_gs_condpower(*n, info_k, z, *info_final, *crit, *sides, *kind, theta, out); }
void SX_gs_curtail(int* n, double* info_k, double* info_final, double* crit, int* sides, int* kind, int* accept, double* theta, double* gamma, double* out, int* rc) { *rc = sc_gs_curtail(*n, info_k, *info_final, *crit, *sides, *kind, *accept, *theta, *gamma, out); }
void SX_gs_imax_fixed(int* k, double* frac, int* mode, double* theta, double* shape, int* free_k, double* alpha_tail, double* beta, int* r, double* out_info, double* b, int* rc) {
  *rc = sc_gs_imax_fixed(*k, frac, *mode, *theta, shape, free_k, *alpha_tail, *beta, *r, out_info, b);
}

void SX_gs_bounds_const(int* k, double* info, int* mode, double* shape, int* free_k, double* alpha_tail, int* r, double* b, double* a, double* out_c, int* rc) {
  *rc = sc_gs_bounds_const(*k, info, *mode, shape, free_k, *alpha_tail, *r, b, a, out_c);
}
void SX_power_events(int* method, double* hr, double* p_alloc, double* alpha, int* sides, double* power, double* events, double* vif, double* out, int* rc) {
  *rc = sc_power_events(*method, *hr, *p_alloc, *alpha, *sides, *power, *events, *vif, out);
}
void SX_power_size(int* method, double* hr, double* ratio, double* sd_x, double* rho, double* r2, double* alpha, int* sides, double* power, double* events, double* n, double* pc, double* pe, double* out, int* rc) {
  *rc = sc_power_size(*method, *hr, *ratio, *sd_x, *rho, *r2, *alpha, *sides, *power, *events, *n, *pc, *pe, out);
}
void SX_power_event_prob(int* k, double* cut, double* haz, int* ncause, int* has_loss, double* loss, double* a, double* f, int* integ, double* sub_hr, double* prob, int* rc) {
  *rc = sc_power_event_prob(*k, cut, haz, *ncause, *has_loss ? loss : nullptr, *a, *f, *integ, *sub_hr, prob);
}
void SX_power_lakatos(int* m, double* dt, int* nstrata, double* strata_w, double* hE, double* hC, double* loss, double* noncomp, double* dropin, int* has_acc, double* accrual, double* q, double* alpha, int* sides, double* power, double* n, double* out, double* seq, int* rc) {
  *rc = sc_power_lakatos(*m, dt, *nstrata, strata_w, hE, hC, loss, noncomp, dropin, 0, *has_acc ? accrual : nullptr, nullptr, *q, *alpha, *sides, *power, *n, out, seq);
}
void SX_power_sim(int* type, int* test, int* m, double* cut, int* nstrata, double* sw, double* h1, int* has_h2, double* h2, double* hr, int* has_loss, double* loss, int* has_nc, double* noncomp, int* has_di, double* dropin, double* q, double* sd_x, double* corr, double* accrual, double* followup, double* alpha, int* sides, double* power, double* n, double* n0, int* nsim, double* tau, int* rmst_est, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_power_sim(*type, *test, *m, cut, *nstrata, sw, h1, *has_h2 ? h2 : nullptr, hr, *has_loss ? loss : nullptr,
                     *has_nc ? noncomp : nullptr, *has_di ? dropin : nullptr, *q, *sd_x, *corr, *accrual, *followup, *alpha, *sides,
                     *power, *n, *n0, *nsim, *tau, *rmst_est, u64(*seed), out);
}
void SX_power_rmst(int* m, double* cut, double* h0, double* hr, int* has_loss, double* loss, double* ratio, double* accrual, double* followup,
                   int* nt, double* tau, double* alpha, int* sides, double* power, double* n, int* estimator, int* msize, int* reps,
                   int* has_phi, double* phi, double* seed, int* use_r, double* out, int* best, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_power_rmst(*m, cut, h0, hr, *has_loss ? loss : nullptr, *ratio, *accrual, *followup, *nt, tau, *alpha, *sides, *power, *n,
                      *estimator, *msize, *reps, *has_phi ? phi : nullptr, u64(*seed), out, best);
}
void SX_sep_expand(int* n, double* time, int* status, int* cause, int* nb, double* breaks, int* cap, int* sub, int* k, int* y, int* d,
                   int* c, int* nrow, int* rc) {
  *rc = sc_sep_expand(*n, time, status, *cause, *nb, breaks, *cap, sub, k, y, d, c, nrow);
}
void SX_sep_discrete(int* nrow, int* nsub, int* nk, int* sub, int* k, int* y, int* d, int* c, int* a, int* py, double* Xy, double* Xy0,
                     double* Xy1, int* pd, double* Xd, double* Xd0, double* Xd1, int* pc, double* Xc, double* Xc0, double* Xc1, int* pa,
                     double* Xa, int* has_w, double* w, int* method, double* cif, double* coef_y, double* coef_d, double* coef_c,
                     double* coef_a, int* iterations, double* wmax, int* has_t, double* tsens, int* rc) {
  *rc = sc_sep_discrete(*nrow, *nsub, *nk, sub, k, y, d, c, a, *py, Xy, Xy0, Xy1, *pd, Xd, Xd0, Xd1, *pc, *pc > 0 ? Xc : nullptr,
                        *pc > 0 ? Xc0 : nullptr, *pc > 0 ? Xc1 : nullptr, *pa, *pa > 0 ? Xa : nullptr, *has_w ? w : nullptr, *method, cif,
                        coef_y, coef_d, coef_c, coef_a, iterations, wmax, *has_t ? tsens : nullptr);
}
void SX_sep_boot(int* nrow, int* nsub, int* nk, int* sub, int* k, int* y, int* d, int* c, int* a, int* py, double* Xy, double* Xy0,
                 double* Xy1, int* pd, double* Xd, double* Xd0, double* Xd1, int* pc, double* Xc, double* Xc0, double* Xc1, int* pa,
                 double* Xa, int* has_w, double* w, int* method, int* has_t, double* tsens, double* sy, double* sd, double* sc, double* sa,
                 int* nb, int* count, double* cif, int* rcs, int* rc) {
  *rc = sc_sep_boot(*nrow, *nsub, *nk, sub, k, y, d, c, a, *py, Xy, Xy0, Xy1, *pd, Xd, Xd0, Xd1, *pc, *pc > 0 ? Xc : nullptr,
                    *pc > 0 ? Xc0 : nullptr, *pc > 0 ? Xc1 : nullptr, *pa, *pa > 0 ? Xa : nullptr, *has_w ? w : nullptr, *method,
                    *has_t ? tsens : nullptr, sy, sd, *pc > 0 ? sc : nullptr, *pa > 0 ? sa : nullptr, *nb, count, cif, rcs);
}
void SX_sep_cover(int* nr, int* id, double* start, double* stop, int* nsub, int* nb, double* breaks, int* row, int* rc) {
  *rc = sc_sep_cover(*nr, id, start, stop, *nsub, *nb, breaks, row);
}
void SX_pepe_mori(int* n, double* time, int* status, int* group, int* cause, double* tau, int* weight, int* type, double* out, int* rc) {
  *rc = sc_pepe_mori(*n, time, status, group, *cause, *tau, *weight, *type, out);
}
void SX_fixed_time_chisq(int* K, double* theta, double* v, double* out, int* rc) {
  *rc = sc_fixed_time_chisq(*K, theta, v, out);
}

// stage S9: adaptive designs (forward only)
void SX_ad_levels(int* test, int* mode, double* alpha, double* alpha0, double* par, double* w, int* r, double* out, int* rc) { *rc = sc_ad_levels(*test, *mode, *alpha, *alpha0, *par, *w, *r, out); }
void SX_ad_fisher_k(int* K, int* mode, double* alpha, double* a0, double* par, double* c, double* P, int* rc) { *rc = sc_ad_fisher_k(*K, *mode, *alpha, a0, par, c, P); }
void SX_ad_fisher_p(int* K, double* c, double* a0, double* P, int* rc) { *rc = sc_ad_fisher_p(*K, c, a0, P); }
void SX_ad_cef(int* test, int* n, double* p1, double* alpha1, double* alpha0, double* crit, double* w, double* out, int* rc) { *rc = sc_ad_cef(*test, *n, p1, *alpha1, *alpha0, *crit, *w, out); }
void SX_ad_crp_gs(int* k, double* info, double* a, double* b, int* at, double* z, double* theta, int* r, double* out, int* rc) { *rc = sc_ad_crp_gs(*k, info, a, b, *at, *z, *theta, *r, out); }
void SX_ad_condpower(int* n, double* a, double* theta, double* info2, double* out, int* rc) { *rc = sc_ad_condpower(*n, a, theta, info2, out); }
void SX_ad_reassess(int* n, double* a, double* theta, double* cp, double* imin, double* imax, double* info, double* achieved, int* rc) { *rc = sc_ad_reassess(*n, a, theta, *cp, *imin, *imax, info, achieved); }
void SX_ad_pvalue(int* test, double* alpha, double* alpha1, double* alpha0, double* w, int* r, int* n, double* p1, double* p2, double* qstage, double* qrep1, double* qrep2, int* rc) { *rc = sc_ad_pvalue(*test, *alpha, *alpha1, *alpha0, *w, *r, *n, p1, p2, qstage, qrep1, qrep2); }
void SX_ad_bound(int* test, double* alpha, double* alpha1, double* alpha0, double* w, int* r, double* gamma, int* n, double* est1, double* se1, double* est2, double* se2, double* lexact, double* lrep1, double* lrep2, int* rc) { *rc = sc_ad_bound(*test, *alpha, *alpha1, *alpha0, *w, *r, *gamma, *n, est1, se1, est2, se2, lexact, lrep1, lrep2); }
void SX_ad_estimates(int* n, double* est1, double* se1, double* est2, double* se2, double* w1, double* rho, double* ml, double* fixed, double* adapt, int* rc) { *rc = sc_ad_estimates(*n, est1, se1, est2, se2, *w1, *rho, ml, fixed, adapt); }
void SX_ad_surv(int* K, double* lr, double* d, double* r, int* usew, double* w, double* dplan, double* crit, double* z, double* p, double* zin, double* hr, double* est, double* se, double* lo, double* hi, int* rc) { *rc = sc_ad_surv(*K, lr, d, r, *usew ? w : nullptr, *usew ? nullptr : dplan, crit, z, p, zin, hr, est, se, lo, hi); }
void SX_ad_cef_inv(int* test, int* n, double* cp0, double* theta, double* info2, double* alpha1, double* alpha0, double* crit, double* w, double* aval, double* out, int* rc) { *rc = sc_ad_cef_inv(*test, *n, cp0, theta, info2, *alpha1, *alpha0, *crit, *w, aval, out); }
void SX_sim_cs(int* n, int* K, int* has_cens, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* tau, double* seed, int* use_r, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_cs(*n, *K, *has_cens, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *tau, u64(*seed), time, cause, tlat, clat);
}
void SX_sim_tt(int* n, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* nt, int* tcause, int* ttype, double* tcut, double* tcoef, double* W, double* tau, double* seed, int* use_r, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_tt(*n, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *nt, tcause, ttype, tcut, tcoef, W, *tau, u64(*seed), time, cause, tlat, clat);
}
void SX_sim_tt_truth(int* nx, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* nt, int* tcause, int* ttype, double* tcut, double* tcoef, double* W, int* m, double* times, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_tt_truth(*nx, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *nt, tcause, ttype, tcut, tcoef, W, *m, times, *tau, cif, surv, rmst);
}
void SX_sim_sd_tt(int* n, int* ldx, int* jb, int* pb, double* beta, double* p0, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* nt, int* ttype, double* tcut, double* tcoef, double* W, double* tau, double* seed, int* use_r, int* has_u1, double* u1, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_sd_tt(*n, *ldx, *jb, *pb, beta, *p0, dist, aft, p, xoff, nknots, knots, theta, X, *nt, ttype, tcut, tcoef, W, *tau, u64(*seed), *has_u1 ? u1 : nullptr, time, cause, tlat, clat);
}
void SX_sim_sd_tt_truth(int* nx, int* ldx, int* jb, int* pb, double* beta, double* p0, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* nt, int* ttype, double* tcut, double* tcoef, double* W, int* m, double* times, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_sd_tt_truth(*nx, *ldx, *jb, *pb, beta, *p0, dist, aft, p, xoff, nknots, knots, theta, X, *nt, ttype, tcut, tcoef, W, *m, times, *tau, cif, surv, rmst);
}
void SX_sim_dcif_tvc(int* n, int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, double* X, int* ntv, double* TV, int* tvuse, int* has_cens, int* pc, int* cdist, int* caft, int* cnknots, double* cknots, double* ctheta, double* Xc, double* tau, double* seed, int* use_r, int* has_u1, double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_dcif_tvc(*n, *p, *K, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, *ntv, TV, tvuse, *has_cens, *pc, *cdist, *caft, *cnknots, cknots, ctheta, Xc, *tau, u64(*seed), *has_u1 ? u1 : nullptr, time, cause, tlat, clat, bad_row);
}
void SX_sim_dcif_tvc_truth(int* nx, int* p, int* K, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, double* X, int* ntv, double* TV, int* tvuse, double* horizon, int* m, double* times, double* tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row, int* rc) {
  *rc = sc_sim_dcif_tvc_truth(*nx, *p, *K, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, *ntv, TV, tvuse, *horizon, *m, times, *tau, cif, plateau, surv, rmst, bad_row);
}
void SX_sim_censor(int* n, int* kind, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* a, double* b, double* seed, int* use_r, int* has_in, double* cin, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_censor(*n, *kind, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *a, *b, u64(*seed), *has_in ? cin : nullptr, out);
}
void SX_sim_apply_censor(int* n, double* cx, double* time, int* cause, double* clat, int* rc) { *rc = sc_sim_apply_censor(*n, cx, time, cause, clat); }
void SX_sim_interval(int* n, int* m, double* visits, double* miss, double* jitter, double* tau, double* tlat, double* clat, int* cause, double* seed, int* use_r, double* left, double* right, int* status, int* nexam, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_interval(*n, *m, visits, *miss, *jitter, *tau, tlat, clat, cause, u64(*seed), left, right, status, nexam);
}
void SX_sim_binary_logit(int* n, int* q, double* Z, double* g0, double* gamma, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_binary_logit(*n, *q, Z, *g0, gamma, u64(*seed), out);
}
void SX_sim_normal_linear(int* n, int* q, double* Z, double* g0, double* gamma, double* sd, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_normal_linear(*n, *q, Z, *g0, gamma, *sd, u64(*seed), out);
}
void SX_sim_discrete(int* n, int* nk, double* breaks, int* p1, int* p, double* X, double* alpha, double* B, double* tau, double* seed, int* use_r, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_discrete(*n, *nk, breaks, *p1, *p, X, alpha, B, *tau, u64(*seed), time, cause, tlat, clat);
}
void SX_sim_discrete_truth(int* nx, int* nk, double* breaks, int* p1, int* p, double* X, double* alpha, double* B, int* mt, double* times, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_discrete_truth(*nx, *nk, breaks, *p1, *p, X, alpha, B, *mt, times, *tau, cif, surv, rmst);
}
void SX_sim_sep_cs(int* nx, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X0, double* X1, double* w, int* j, int* m, double* times, double* tmax, double* out, int* rc) {
  *rc = sc_sim_sep_cs(*nx, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X0, X1, w, *j, *m, times, *tmax, out);
}
void SX_sim_cov(int* n, int* p, int* type, double* a, double* b, int* nlev, double* prob, int* has_r, double* R, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_cov(*n, *p, type, a, b, nlev, prob, *has_r ? R : nullptr, u64(*seed), out);
}
void SX_sim_frailty(int* n, int* m, int* dist, double* variance, int* has_r, double* R, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_frailty(*n, *m, *dist, *variance, *has_r ? R : nullptr, u64(*seed), out);
}
void SX_sim_cluster_uniform(int* n, double* variance, double* logz, double* seed, int* use_r, double* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_cluster_uniform(*n, *variance, logz, u64(*seed), out);
}
void SX_sim_marker(int* n, double* risk, double* noise, double* intercept, double* slope, double* seed, int* use_r, double* score, double* pred, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_marker(*n, risk, *noise, *intercept, *slope, u64(*seed), score, pred);
}
void SX_sim_marker_truth(int* N, int* G, double* F, double* noise, double* intercept, double* slope, int* nthr, double* thr, int* ncurve, double* p_curve, double* out, double* curve, double* nb, double* nb_all, int* rc) {
  *rc = sc_sim_marker_truth(*N, *G, F, *noise, *intercept, *slope, *nthr, thr, *ncurve, p_curve, out, curve, nb, nb_all);
}
void SX_sim_additive_check(int* n, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* bad_row, int* bad_cause, int* rc) {
  *rc = sc_sim_additive_check(*n, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, bad_row, bad_cause);
}
void SX_sim_cure(int* n, int* mixture, int* ldx, int* pz, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* Z, double* g0, double* gamma, double* tau, double* seed, int* use_r, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_cure(*n, *mixture, *ldx, *pz, dist, aft, p, xoff, nknots, knots, theta, X, Z, *g0, gamma, *tau, u64(*seed), time, cause, tlat, clat);
}
void SX_sim_cure_truth(int* nx, int* mixture, int* ldx, int* pz, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* Z, double* g0, double* gamma, int* m, double* times, double* tau, double* pi, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_cure_truth(*nx, *mixture, *ldx, *pz, dist, aft, p, xoff, nknots, knots, theta, X, Z, *g0, gamma, *m, times, *tau, pi, surv, rmst);
}
void SX_sim_calib(int* n, int* K, double* time, int* cause, int* kind, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* a, double* b, double* target, int* has_sh, double* shares, double* lambda, double* prob, double* step, double* min_cens, double* max_cens, int* rc) {
  *rc = sc_sim_calib(*n, *K, time, cause, *kind, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *a, *b, *target, *has_sh ? shares : nullptr, lambda, prob, step, min_cens, max_cens);
}
void SX_sim_cs_truth(int* nx, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* m, double* times, double* tmax, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_cs_truth(*nx, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *m, times, *tmax, *tau, cif, surv, rmst);
}
void SX_sim_sd(int* n, int* has_cens, int* ldx, int* jb, int* pb, double* beta, double* p0, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* tau, double* seed, int* use_r, int* has_u1, double* u1, double* time, int* cause, double* tlat, double* clat, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_sd(*n, *has_cens, *ldx, *jb, *pb, beta, *p0, dist, aft, p, xoff, nknots, knots, theta, X, *tau, u64(*seed), *has_u1 ? u1 : nullptr, time, cause, tlat, clat);
}
void SX_sim_sd_truth(int* nx, int* ldx, int* jb, int* pb, double* beta, double* p0, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, int* m, double* times, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_sd_truth(*nx, *ldx, *jb, *pb, beta, *p0, dist, aft, p, xoff, nknots, knots, theta, X, *m, times, *tau, cif, surv, rmst);
}
void SX_sim_dcif(int* n, int* p, int* K, int* constrained, int* family, int* nw, int* nv, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, double* X, double* W, double* V, int* has_cens, int* pc, int* cdist, int* caft, int* cnknots, double* cknots, double* ctheta, double* Xc, double* tau, double* seed, int* use_r, int* has_u1, double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_dcif(*n, *p, *K, *constrained, *family, *nw, *nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, *has_cens, *pc, *cdist, *caft, *cnknots, cknots, ctheta, Xc, *tau, u64(*seed), *has_u1 ? u1 : nullptr, time, cause, tlat, clat, bad_row);
}
void SX_sim_dcif_truth(int* nx, int* p, int* K, int* constrained, int* family, int* nw, int* nv, int* alpha_free, double* alpha_value, int* baseline, int* n_knots, double* knots, double* theta, double* X, double* W, double* V, int* m, double* times, double* tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row, int* rc) {
  *rc = sc_sim_dcif_truth(*nx, *p, *K, *constrained, *family, *nw, *nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, *m, times, *tau, cif, plateau, surv, rmst, bad_row);
}

void SX_sim_curves(int* n, int* m, int* K, double* times, double* cif, int* step, double* seed, int* use_r, double* time, int* cause, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_curves(*n, *m, *K, times, cif, *step, u64(*seed), time, cause);
}
void SX_sim_performance(int* n, double* estimate, double* se, double* lower, double* upper, double* p, double* truth, double* null_value, double* level, double* alpha, double* out, int* rc) {
  *rc = sc_sim_performance(*n, estimate, se, lower, upper, p, truth, *null_value, *level, *alpha, out);
}
void SX_seed_stream(int* seed, int* k, int* out, int* rc) {
  *rc = sc_seed_stream(*seed, *k, out);
}
void SX_sim_seeds(int* n, double* seed, int* use_r, int* out, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_seeds(*n, u64(*seed), out);
}
void SX_sim_pwx(int* n, int* J, int* K, double* grid, double* rate, double* seed, int* use_r, double* time, int* cause, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_pwx(*n, *J, *K, grid, rate, u64(*seed), time, cause);
}
void SX_sim_pwx_truth(int* n, int* J, int* K, double* grid, double* rate, int* m, double* times, double* tau, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_pwx_truth(*n, *J, *K, grid, rate, *m, times, *tau, cif, surv, rmst);
}
void SX_trial_accrual(int* n, int* m, double* cut, double* rate, double* seed, int* use_r, double* entry, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_trial_accrual(*n, *m, cut, rate, u64(*seed), entry);
}
void SX_sim_switch(int* n, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X0, double* X1, double* rate, double* seed, int* use_r, double* time, int* cause, double* sw, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_switch(*n, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X0, X1, rate, u64(*seed), time, cause, sw);
}
void SX_sim_switch_truth(int* nx, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X0, double* X1, double* rate, int* m, double* times, double* tmax, double* tau_r, double* cif, double* surv, double* rmst, int* rc) {
  *rc = sc_sim_switch_truth(*nx, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X0, X1, rate, *m, times, *tmax, *tau_r, cif, surv, rmst);
}
void SX_trial_looks(int* n, double* entry, double* time, int* counted, int* nev, double* target, int* ncal, double* calendar, double* end, double* when, int* events, int* enrolled, int* reached, int* rc) {
  *rc = sc_trial_looks(*n, entry, time, counted, *nev, *nev > 0 ? target : nullptr, *ncal, *ncal > 0 ? calendar : nullptr, *end, when, events, enrolled, reached);
}
void SX_trial_cut(int* n, double* entry, double* time, int* status, double* c, double* time_out, int* status_out, int* rc) {
  *rc = sc_trial_cut(*n, entry, time, status, *c, time_out, status_out);
}
void SX_sim_piece(int* n, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* a, double* b, double* seed, int* use_r, double* time, int* cause, int* rc) {
  RStream rs(*use_r != 0);
  *rc = sc_sim_piece(*n, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *a, *b, u64(*seed), time, cause);
}
void SX_sim_piece_truth(int* n, int* K, int* ldx, int* dist, int* aft, int* p, int* xoff, int* nknots, double* knots, double* theta, double* X, double* a, double* b, double* dF, double* surv, double* rm, int* rc) {
  *rc = sc_sim_piece_truth(*n, *K, *ldx, dist, aft, p, xoff, nknots, knots, theta, X, *a, *b, dF, surv, rm);
}
// ---- random forests (sc_rf_*) ----
void SX_rf_grow(int* family, int* splitrule, int* n, int* p, int* q, double* X, int* xtype, double* Y, int* ytype, int* has_id, int* id, int* has_cluster, int* cluster, int* has_w, double* w, int* has_cause_w, double* cause_w, int* ip, double* dp, int* b0, int* nb, double* seed, int* nthreads, int* cap_node, int* cap_coef, int* cap_bits, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, double* cut, double* miss, double* gain, int* coef_var, double* coef_val, int* level_bits, int* inbag, int* out_size, int* rc, int* use_r) {
  RStream rs(*use_r != 0);
  *rc = sc_rf_grow(*family, *splitrule, *n, *p, *q, X, xtype, Y, ytype, *has_id ? id : nullptr, *has_cluster ? cluster : nullptr, *has_w ? w : nullptr, *has_cause_w ? cause_w : nullptr, ip, dp, *b0, *nb, u64(*seed), *nthreads, *cap_node, *cap_coef, *cap_bits, tree_start, var, left, right, coef_start, coef_n, level_start, cut, miss, gain, coef_var, coef_val, level_bits, inbag, out_size);
}
void SX_rf_apply(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* p, int* xtype, int* m, double* X, int* nthreads, int* leaf, int* rc) {
  *rc = sc_rf_apply(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *p, xtype, *m, X, *nthreads, leaf);
}
void SX_rf_leaf_values(int* estimand, int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* q, double* Y, int* ytype, int* leaf, int* inbag, int* honest, int* ngrid, int* has_grid, double* grid, int* has_weight, double* weight, double* horizon, int* ncause, int* nthreads, double* value, int* rc) {
  *rc = sc_rf_leaf_values(*estimand, *ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, *q, Y, ytype, leaf, inbag, *honest, *ngrid, *has_grid ? grid : nullptr, *has_weight ? weight : nullptr, *horizon, *ncause, *nthreads, value);
}
void SX_rf_average(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* d, double* value, int* m, int* new_leaf, int* inbag, int* oob, int* nthreads, double* out, int* has_tree_out, double* tree_out, int* rc) {
  *rc = sc_rf_average(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *d, value, *m, new_leaf, inbag, *oob, *nthreads, out, *has_tree_out ? tree_out : nullptr);
}
void SX_rf_weighted(int* type, int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* q, double* Y, int* leaf, int* inbag, int* honest, int* m, int* new_leaf, int* oob, int* ngrid, int* has_grid, double* grid, int* nthreads, double* out, int* has_tree_out, double* tree_out, int* rc) {
  *rc = sc_rf_weighted(*type, *ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, *q, Y, leaf, inbag, *honest, *m, new_leaf, *oob, *ngrid, *has_grid ? grid : nullptr, *nthreads, out, *has_tree_out ? tree_out : nullptr);
}
void SX_rf_variance(int* ntree, int* m, int* n, double* tree, int* inbag, int* method, int* group, int* subsample, int* nthreads, double* var, int* rc) {
  *rc = sc_rf_variance(*ntree, *m, *n, tree, inbag, *method, *group, *subsample, *nthreads, var);
}
void SX_rf_error(int* n, int* d, double* pred, int* q, double* y, int* measure, int* col, int* ycol, int* nclass, int* cause, double* out, int* rc) {
  *rc = sc_rf_error(*n, *d, pred, *q, y, *measure, *col, *ycol, *nclass, *cause, out);
}
void SX_rf_brier_data(int* n, double* time, int* status, int* cause, int* nt, double* times, double* W, int* surv, double* out, int* rc) {
  *rc = sc_rf_brier_data(*n, time, status, *cause, *nt, times, W, *surv, out);
}
void SX_rf_error_path(int* ntree, int* n, int* d, double* tree, int* inbag, int* measure, int* q, double* y, int* col, int* ycol, int* nclass, int* cause, int* block, int* nstep, double* out, int* rc) {
  *rc = sc_rf_error_path(*ntree, *n, *d, tree, inbag, *measure, *q, y, *col, *ycol, *nclass, *cause, *block, *nstep, out);
}
void SX_rf_vimp(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* p, double* X, int* xtype, int* q, double* Y, int* inbag, int* d, double* value, int* nspec, int* has_spec, int* spec, int* type, int* ngroup, int* group, int* has_cond, int* cond, int* ensemble, double* seed, int* nthreads, double* out, int* rc, int* use_r) {
  RStream rs(*use_r != 0);
  *rc = sc_rf_vimp(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, *p, X, xtype, *q, Y, inbag, *d, value, *nspec, *has_spec ? spec : nullptr, *type, *ngroup, group, *has_cond ? cond : nullptr, *ensemble, u64(*seed), *nthreads, out);
}
void SX_rf_vimp_variance(int* K, int* p, double* sub, int* has_full, double* full, int* n, int* b, int* jackknife, double* var, int* rc) {
  *rc = sc_rf_vimp_variance(*K, *p, sub, *has_full ? full : nullptr, *n, *b, *jackknife, var);
}
void SX_rf_min_depth(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* p, double* depth, double* threshold, int* rc) {
  *rc = sc_rf_min_depth(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *p, depth, threshold);
}
void SX_rf_partial(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* p, double* X, int* xtype, int* d, double* value, int* xvar, int* ngrid, double* xgrid, int* nthreads, double* out, int* has_ice, double* ice, int* rc) {
  *rc = sc_rf_partial(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, *p, X, xtype, *d, value, *xvar, *ngrid, xgrid, *nthreads, out, *has_ice ? ice : nullptr);
}
void SX_rf_linkage_order(int* n, double* D, int* out, int* rc) { *rc = sc_rf_linkage_order(*n, D, out); }
void SX_rf_proximity(int* n, int* ntree, int* leaf, int* inbag, int* oob, int* nthreads, double* prox, int* rc) {
  *rc = sc_rf_proximity(*n, *ntree, leaf, inbag, *oob, *nthreads, prox);
}
void SX_rf_distance(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* leaf, int* nthreads, double* out, int* rc) {
  *rc = sc_rf_distance(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, leaf, *nthreads, out);
}
void SX_rf_impute(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* n, int* p, double* X, int* xtype, int* missing, int* leaf, int* inbag, int* honest, int* nthreads, double* out, int* rc) {
  *rc = sc_rf_impute(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *n, *p, X, xtype, missing, leaf, inbag, *honest, *nthreads, out);
}
void SX_rf_synthetic(int* n, int* p, double* X, int* xtype, int* method, double* seed, double* out, int* rc, int* use_r) {
  RStream rs(*use_r != 0);
  *rc = sc_rf_synthetic(*n, *p, X, xtype, *method, u64(*seed), out);
}
void SX_rf_sid_count(int* p, int* xtype, int* rc) {
  *rc = sc_rf_sid_count(*p, xtype);
}
void SX_rf_sidify(int* n, int* p, double* X, int* xtype, double* delta, double* main_out, double* inter, int* inter_type, int* dummy, int* rc) {
  *rc = sc_rf_sidify(*n, *p, X, xtype, *delta, main_out, inter, inter_type, dummy);
}
void SX_rf_ordinal_sets(int* J, int* nset, int* nperm, double* seed, double* border, double* score, int* rc, int* use_r) {
  RStream rs(*use_r != 0);
  *rc = sc_rf_ordinal_sets(*J, *nset, *nperm, u64(*seed), border, score);
}
void SX_rf_ordinal_class(int* n, int* J, double* z, double* border, int* out, int* rc) {
  *rc = sc_rf_ordinal_class(*n, *J, z, border, out);
}
void SX_rf_ordinal_vote(int* ntree, int* m, int* J, double* tree, int* inbag, int* oob, double* border, int* out, int* rc) {
  *rc = sc_rf_ordinal_vote(*ntree, *m, *J, tree, inbag, *oob, border, out);
}
void SX_rf_ordinal_performance(int* n, int* J, int* y, int* yhat, int* has_weight, double* weight, double* out, int* rc) {
  *rc = sc_rf_ordinal_performance(*n, *J, y, yhat, *has_weight ? weight : nullptr, out);
}
void SX_rf_survival_q(int* n, int* K, int* has_grid, double* grid, double* S, double* horizon, int* target, double* Q, int* rc) {
  *rc = sc_rf_survival_q(*n, *K, *has_grid ? grid : nullptr, S, *horizon, *target, Q);
}
void SX_rf_causal_survival(int* n, int* K, int* has_grid, double* grid, double* SC, double* Q, double* q0, double* W, double* e, double* m, double* time, int* event, double* horizon, int* target, double* num, double* den, int* rc) {
  *rc = sc_rf_causal_survival(*n, *K, *has_grid ? grid : nullptr, SC, Q, q0, W, e, m, time, event, *horizon, *target, num, den);
}
void SX_rf_average_effect(int* n, double* tau, double* num, double* den, double* e, int* has_cluster, int* cluster, int* has_keep, int* keep, double* est, double* se, int* has_gamma, double* gamma, int* rc) {
  *rc = sc_rf_average_effect(*n, tau, num, den, e, *has_cluster ? cluster : nullptr, *has_keep ? keep : nullptr, est, se, *has_gamma ? gamma : nullptr);
}
void SX_rf_classify(int* n, int* nclass, double* prob, int* has_prior, double* prior, int* out, int* rc) {
  *rc = sc_rf_classify(*n, *nclass, prob, *has_prior ? prior : nullptr, out);
}
void SX_rf_holdout(int* n, int* d_without, double* without, int* d_with, double* with_x, int* q, double* y, int* measure, int* col, int* ycol, int* nclass, int* cause, double* out, int* rc) {
  *rc = sc_rf_holdout(*n, *d_without, without, *d_with, with_x, *q, y, *measure, *col, *ycol, *nclass, *cause, out);
}
void SX_rf_tree_table(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* b, int* n, int* leaf, double* w, int* has_status, int* status, int* cause, int* out_parent, int* out_depth, double* out_rows, double* out_ev_all, double* out_ev_cause, int* rc) {
  *rc = sc_rf_tree_table(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *b, *n, leaf, w, *has_status ? status : nullptr, *cause, out_parent, out_depth, out_rows, out_ev_all, out_ev_cause);
}
void SX_rf_tree_distance(int* ntree, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, int* has_coef_var, int* coef_var, double* cut, double* miss, double* gain, int* has_coef_val, double* coef_val, int* has_level_bits, int* level_bits, int* type, int* p, int* n, int* has_leaf, int* leaf, int* m, int* d, int* has_pred, double* pred, int* nthreads, double* out, int* rc) {
  *rc = sc_rf_tree_distance(*ntree, tree_start, var, left, right, coef_start, coef_n, level_start, *has_coef_var ? coef_var : nullptr, cut, miss, gain, *has_coef_val ? coef_val : nullptr, *has_level_bits ? level_bits : nullptr, *type, *p, *n, *has_leaf ? leaf : nullptr, *m, *d, *has_pred ? pred : nullptr, *nthreads, out);
}
void SX_rf_representative(int* ntree, double* dist, double* mean_out, int* best, int* rc) {
  *rc = sc_rf_representative(*ntree, dist, mean_out, best);
}
void SX_lpb_calibrate(int* n, int* g, double* grid, double* time, int* status, double* F1, int* has_H1, double* H1, double* S, double* G, int* nb, double* beta, double* alpha, int* nthreads, double* out_w, double* out_u, double* out_c, int* best, int* rc) {
  *rc = sc_lpb_calibrate(*n, *g, grid, time, status, F1, *has_H1 ? H1 : nullptr, S, G, *nb, beta, *alpha, *nthreads, out_w, out_u, out_c, best);
}
void SX_lpb_bounds(int* n, int* g, double* grid, double* F1, int* nb, double* beta, double* out, int* rc) {
  *rc = sc_lpb_bounds(*n, *g, grid, F1, *nb, beta, out);
}
// ---- end of random forests ----
