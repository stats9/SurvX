.base_codes <- c(gompertz = 0L, gompertz3 = 1L, weibull = 2L, mix_weibull = 3L, mix_loglogistic = 4L,
                 mix_lognormal = 5L, logistic3 = 6L, spline = 7L)

.cond_codes <- c(logistic = 0L, weibull = 1L, loglogistic = 2L, lognormal = 3L)

.cond_names <- function(cond) {
  switch(cond, logistic = c("log_b", "c"), lognormal = c("mu", "log_sigma"), c("log_lambda", "log_kappa"))
}

.parse_link <- function(lk) {
  if (is.numeric(lk)) {
    if (length(lk) != 1L || !is.finite(lk) || lk < 0) stop("a numeric link is the fixed alpha of the generalized odds rate family (0 = PH, 1 = PO) and must be one finite number, 0 or larger", call. = FALSE)
    return(list(free = 0L, value = as.double(lk), name = paste0("alpha=", lk)))
  }
  if (identical(lk, "PH")) return(list(free = 0L, value = 0, name = "PH"))
  if (identical(lk, "PO")) return(list(free = 0L, value = 1, name = "PO"))
  if (identical(lk, "GOR")) return(list(free = 1L, value = 0.5, name = "GOR"))
  stop("link must be \"PH\", \"PO\", \"GOR\" or a number", call. = FALSE)
}

.base_names <- function(baseline, nk) {
  switch(baseline,
    gompertz = c("rho", "log_tau"),
    gompertz3 = c("rho", "log_tau", "zeta"),
    weibull = c("log_lambda", "log_kappa"),
    mix_weibull = , mix_loglogistic = c("logit_p", "log_lambda", "log_kappa"),
    mix_lognormal = c("logit_p", "mu", "log_sigma"),
    logistic3 = c("log_b", "c", "logit_p"),
    spline = paste0("gamma", seq_len(max(nk, 2L)) - 1L))
}

#' Direct parametric regression for cumulative incidence functions
#'
#' @description
#' Models the cumulative incidence of every cause directly with a parametric form, following Jeong
#' and Fine (2006, 2007):
#' \deqn{F_k(t \mid z) = 1 - \{1 + \alpha_k e^{\beta_k^\top z} u_k(t)\}^{-1/\alpha_k},}
#' a generalized odds-rate model in which \eqn{\alpha_k \to 0} gives proportional subdistribution
#' hazards (the Fine-Gray model with a parametric baseline) and \eqn{\alpha_k = 1} proportional odds
#' of the cumulative incidence. Three estimators are available: the full likelihood of all causes,
#' a weighted estimator for one cause, and a constrained model for two or more causes whose
#' incidences add up to one. The joint and weighted estimators also take delayed entry, case weights, clusters, strata,
#' offsets and time-varying effects of a spline baseline; the weighted estimator also takes censoring groups and Cox models
#' for the censoring and entry times, with the same arguments as \code{\link{fg}}. The constrained model takes delayed
#' entry, case weights and clusters.
#'
#' \strong{Use it when} smooth, parametric cumulative incidences are wanted (extrapolation, the
#' long-term incidence \eqn{F_k(\infty)}, health-economic models), when the effect is better described
#' on the odds scale, or when all causes are to be modelled together with coherent predictions.
#' \strong{Use something else when} no assumption on the shape of the incidence is wanted:
#' \code{\link{fg}}; or the question is about rates: \code{\link{csc}}.
#' @param formula \code{Event(time, status) ~ covariates} (or \code{~ 1}); status 0 = censored,
#'   1, 2, ..., K = cause. \code{Event(time, status, entry = entry)} gives delayed entry (left truncation),
#'   and the formula may contain \code{strata()}, \code{cluster()} and \code{offset()}; these, like
#'   \code{weights}, \code{cause_offset} and \code{tvc}, are available with
#'   \code{estimation = "joint"} and \code{"weighted"}; \code{"constrained"} takes delayed entry, \code{weights}
#'   and \code{cluster()} (see the section Delayed entry, weights, clusters, strata, offsets and
#'   time-varying effects). For interval-censored times,
#'   \code{Interval(left, right, cause = cause) ~ covariates} (see the section Interval-censored
#'   data).
#' @param data a data frame. Rows with missing values are removed.
#' @param baseline the baseline family, one for all causes or one per cause (see Details):
#'   \code{"gompertz"} (default), \code{"gompertz3"}, \code{"weibull"}, \code{"mix_weibull"},
#'   \code{"mix_loglogistic"}, \code{"mix_lognormal"}, \code{"logistic3"} or \code{"spline"}.
#'   Families with a plateau (Gompertz with \eqn{\rho < 0}, the mixtures, \code{"logistic3"}) estimate
#'   the long-term incidence \eqn{F_k(\infty)}; \code{"weibull"} and \code{"spline"} go to 1.
#' @param link \code{"PH"} (\eqn{\alpha = 0}, default), \code{"PO"} (\eqn{\alpha = 1}), \code{"GOR"}
#'   (\eqn{\alpha} estimated), or a number, 0 or larger, giving a fixed \eqn{\alpha}; one value for all causes or one per
#'   cause (any other number of values is refused).
#' @param estimation \code{"joint"} (default): all causes by the full likelihood. \code{"weighted"}:
#'   the cause of interest alone, with censoring weights as in Fine and Gray, so that no model for
#'   the other causes is needed. \code{"constrained"}: all causes, with incidences that add up to one
#'   at infinity for every covariate value (Shi, Cheng and Jeong 2013 for two causes; extended here to
#'   any number of causes). See Details.
#' @param cause the cause of interest for \code{"weighted"} and \code{"constrained"}.
#' @param cond \code{"constrained"} only: the distribution \eqn{G_k} of the time to a competing
#'   event given that it occurs: \code{"logistic"} (modified logistic, as in Shi et al.; default),
#'   \code{"weibull"}, \code{"loglogistic"} or \code{"lognormal"}. One value for all competing
#'   causes, or one per competing cause (in the order of the cause codes, the cause of interest left
#'   out).
#' @param timing \code{"constrained"} only: covariates of the time to a competing event, through an
#'   accelerated failure time model for \eqn{G_k} (see the section Covariates of the time
#'   distributions). A one-sided formula such as \code{~ age} for every competing cause, or a list
#'   of them named by the competing causes, such as \code{list("2" = ~ age, "3" = ~ age + sex)}.
#'   Its terms must also be terms of the model formula. \code{NULL} (default): \eqn{G_k} has no
#'   covariates, the model of Shi, Cheng and Jeong (2013).
#' @param shape \code{"constrained"} only: covariates of the shape of \eqn{G_k} (the same forms as
#'   \code{timing}). With \code{timing}, the time ratio then changes with time.
#' @param df degrees of freedom of the spline baseline.
#' @param knots optional list with one vector for each cause: the knots (log time, increasing, boundary knots first and last),
#'   for the spline baseline; a list of another length or a vector is refused. With \code{"weighted"} also one vector, the knots of the
#'   cause of interest.
#' @param constraint \code{"joint"} only: keep the sum of the fitted incidences below 1 within
#'   follow-up (see Details). \code{TRUE} with another \code{estimation} is refused.
#' @param censoring_grid \code{"weighted"} only: coarsen the estimated censoring distribution to at
#'   most this many support points (0 = exact). With the PH link the exact fit is linear in the
#'   sample size; with other links its cost grows with the number of competing events times the
#'   number of support points (a few seconds at \eqn{n = 10000}), and a grid can shorten it. With delayed
#'   entry, censoring groups or a censoring model the grid coarsens the cut points of the weights of every
#'   group in the same way; the variance \code{"ipcw"} is always computed on the exact weights.
#' @param variance \code{"weighted"} only: the standard errors. \code{"ipcw"} (default): sandwich
#'   variance that includes the effect of estimating the censoring distribution (see Details).
#'   \code{"robust"}: sandwich variance with the censoring distribution treated as known.
#'   \code{"model"}: inverse information of the weighted pseudo-likelihood. All three matrices are
#'   kept in \code{fit@diagnostics} (\code{vcov_ipcw}, \code{vcov_robust}) and
#'   \code{fit@vcov_model}. With \code{cluster()} in the formula \code{"ipcw"} and \code{"robust"} are sums
#'   over the clusters. Ignored for the other estimators.
#' @param weights optional case weights (every estimator), one non-negative number per row of
#'   \code{data}. Each contribution to the log-likelihood is multiplied by its weight; integer weights give the
#'   same fit as repeated rows. With weights that are not frequencies, use \code{robust = TRUE} (joint, constrained) or the
#'   default \code{variance = "ipcw"} (weighted). With \code{"weighted"} the weights also enter the estimates of the
#'   censoring and entry distributions, as in \code{\link{fg}}.
#' @param robust \code{"joint"} and \code{"constrained"}: \code{TRUE} gives the robust (sandwich) standard errors, also
#'   the default when the formula has \code{cluster()}; \code{fit@vcov_model} keeps the inverse
#'   information. With \code{"weighted"} the standard errors are chosen by \code{variance}.
#' @param cause_offset \code{"joint"} and \code{"weighted"}: offsets of single causes, a named list of one-sided
#'   formulas such as \code{list("2" = ~ log(w))}; added to the \code{offset()} of the formula, which
#'   acts on every cause. With \code{"weighted"} only the cause of interest can be named.
#' @param tvc \code{"joint"} and \code{"weighted"}: time-varying effects of a spline baseline, a one-sided formula such
#'   as \code{~ x} (every cause) or a list of them named by the causes, such as
#'   \code{list("1" = ~ x)}. Every term must also be a term of the model formula, and the causes must
#'   have \code{baseline = "spline"}. With \code{"weighted"} only the cause of interest can be named.
#' @param censoring_strata \code{"weighted"} only: a one-sided formula, for example \code{~ site} or
#'   \code{~ strata(site, sex)}, giving groups within which the censoring distribution (and, with delayed entry,
#'   the entry distribution) is estimated separately. Default: the model \code{strata()}, as in \code{\link{fg}}.
#' @param entry_weights \code{"weighted"} with delayed entry only: \code{"zhang"} (default) or \code{"geskus"}, the
#'   weights of subjects with a competing event, as in \code{\link{fg}} (see the section Delayed entry, weights,
#'   clusters, strata, offsets and time-varying effects). Not used with a censoring model.
#' @param censoring \code{"weighted"} only: a one-sided formula, for example \code{~ age + sex}, for a Cox model of
#'   the censoring time; the weights of the competing events then depend on the covariates (Fine and Gray 1999,
#'   sec. 4). Same meaning and refusals as in \code{\link{fg}}: with delayed entry not together with
#'   \code{strata()} or \code{censoring_strata}.
#' @param truncation \code{"weighted"} with delayed entry and \code{censoring} only: a one-sided formula for a Cox
#'   model of the entry time in reversed time (Vakulenko-Lagun et al. 2022), as in \code{\link{fg}}.
#' @param init optional starting values on the estimation scale, one for each parameter of \code{coef(fit)}, in its order.
#' @param max_iter,tol iteration limit and convergence tolerance.
#' @details
#' \subsection{Estimators}{
#' \describe{
#'   \item{\code{"joint"}}{all causes jointly by the full likelihood of Jeong and Fine (2006, 2007):
#'     events of cause \eqn{k} contribute \eqn{f_k(t)}, censored subjects
#'     \eqn{1 - \sum_k F_k(t)}. Efficient when every cause is modelled correctly; appropriate when a
#'     share of the subjects never fails (the incidences level off below a total of one).}
#'   \item{\code{"weighted"}}{the cause of interest alone. Subjects who fail from a competing cause
#'     enter through the Kaplan-Meier estimate of the censoring distribution, as in Fine and Gray
#'     (1999), so no model for the other causes is needed (Geskus 2011; Lambert, Wilkes and
#'     Crowther 2017). The likelihood is that of the weighted counting-process rows of the subdistribution,
#'     cut at every jump of the weights and continued to the largest observed time; with delayed entry,
#'     censoring groups or a censoring model the weights are those of \code{\link{fg}} (section Delayed entry,
#'     weights, clusters, strata, offsets and time-varying effects). The weights depend on the Kaplan-Meier estimate of the censoring
#'     distribution, and by default (\code{variance = "ipcw"}) the standard errors account for it:
#'     the sandwich estimator uses, for every subject, the derivative of the total score with respect
#'     to a case weight of that subject with the Kaplan-Meier estimate recomputed (the infinitesimal
#'     jackknife), the discrete form of the correction term of Fine and Gray (1999, Sec. 3.2). It is
#'     computed on the exact censoring distribution also when \code{censoring_grid > 0}. The
#'     correction mostly concerns the baseline parameters, and with them the predicted and long-term
#'     incidences; for the regression coefficients it is usually small. \code{logLik} is a weighted
#'     pseudo-likelihood: use it only to compare links or baselines of weighted fits.}
#'   \item{\code{"constrained"}}{causes with asymptotes that add up to one. With two causes this is
#'     the model of Shi, Cheng and Jeong (2013): the cause of interest as above and
#'     \eqn{F_2(t \mid z) = \{1 - F_1(\infty \mid z)\} G(t)}. With \eqn{K \ge 3} causes the
#'     remaining long-run risk is shared among the competing causes by a multinomial logit,
#'     \deqn{F_k(t \mid z) = \{1 - F_1(\infty \mid z)\}\, \pi_k(z)\, G_k(t), \qquad
#'       \pi_k(z) = \frac{\exp(\gamma_k + \delta_k^\top z)}{\sum_{j} \exp(\gamma_j + \delta_j^\top z)},}
#'     with the first competing cause as reference (\eqn{\gamma = 0, \delta = 0}), so that
#'     \eqn{\sum_k F_k(\infty \mid z) = 1} for every \eqn{z}. The cause of interest keeps the direct
#'     regression model and its interpretation; the share of each competing cause can depend on the
#'     covariates, in the manner of the mixture model of Larson and Dinse (1985). By default
#'     \eqn{G_k} has no covariates; \code{timing} and \code{shape} let covariates change when the
#'     competing events occur (section Covariates of the time distributions). Needs a baseline with a
#'     plateau for the cause of interest (not \code{"weibull"}, not \code{"spline"}). Appropriate
#'     when every subject eventually fails from one of the causes.}
#' }
#' }
#' \subsection{Baseline families}{
#' Baseline families (\code{baseline}) and their parameters on the scale used for estimation:
#' \describe{
#'   \item{\code{"gompertz"}}{\eqn{u(t) = \tau (e^{\rho t} - 1)/\rho}; \code{rho, log_tau}. Jeong and Fine (2006).}
#'   \item{\code{"gompertz3"}}{three-parameter Gompertz; \code{rho, log_tau, zeta}. Haile et al. (2016).}
#'   \item{\code{"weibull"}}{\eqn{u(t) = (\lambda t)^\kappa}; \code{log_lambda, log_kappa}.}
#'   \item{\code{"mix_weibull"}, \code{"mix_loglogistic"}, \code{"mix_lognormal"}}{baseline CIF
#'     \eqn{F_0(t) = p\,G(t)} with \eqn{G} a Weibull, log-logistic or log-normal distribution function;
#'     \code{logit_p} and two parameters of \eqn{G}. Cheng (2009), Larson and Dinse (1985).}
#'   \item{\code{"logistic3"}}{modified three-parameter logistic baseline CIF; \code{log_b, c, logit_p}.
#'     Cheng (2009), Shi, Cheng and Jeong (2013).}
#'   \item{\code{"spline"}}{\eqn{\log u(t)} a restricted cubic spline in \eqn{\log t} with \code{df}
#'     degrees of freedom; \code{gamma0, gamma1, ...}. Royston and Parmar (2002), Mozumder et al. (2018).}
#' }
#' For baselines given as a CIF (the mixtures and \code{"logistic3"}) the baseline is the CIF at \eqn{z = 0}, and the model itself
#' depends on the origin of the covariates: centre continuous covariates. A covariate far from 0 (mean above 16 standard
#' deviations, such as a calendar year) gives a warning. The other families absorb a shift of the covariates: the model does not
#' depend on their origin, and covariates far from 0 are centred during the fit.
#' }
#' \subsection{Coherence and convergence}{
#' The published models do not force \eqn{\sum_k F_k \le 1}. By default the model is fitted as
#' published and \code{fit@diagnostics} reports how many subjects have a fitted sum above 1 within
#' follow-up and at infinity. \code{constraint = TRUE} keeps the sum below 1 within follow-up.
#'
#' A fit is reported as converged only at a stationary point with a positive definite information
#' matrix. Families with a plateau are not identified when the data show no plateau; such fits
#' are flagged and their standard errors should not be used.
#' }
#' @section Delayed entry, weights, clusters, strata, offsets and time-varying effects:
#' These are available with the joint estimator (\code{estimation = "joint"}), all but delayed entry also with
#' interval-censored data, and with the weighted estimator (\code{estimation = "weighted"}; \code{robust} excepted, the
#' variance is chosen by \code{variance}). The constrained estimator takes delayed entry, case weights, \code{robust} and
#' clusters, and refuses strata, offsets and time-varying effects with a message (its time distributions take covariates
#' through \code{timing} and \code{shape}). The items below describe the joint estimator; the weighted and constrained
#' estimators are described after them.
#' \describe{
#'   \item{Delayed entry}{a subject who enters at time \eqn{e_i} is observed only because no event occurred
#'     before \eqn{e_i}. Every contribution of the joint likelihood (an event, a censored time, an interval) is
#'     divided by \eqn{S(e_i) = 1 - \sum_k F_k(e_i \mid z_i)}, the conditioning of Klein and Moeschberger
#'     (2003, Sec. 3.5) applied to the likelihood of Jeong and Fine (2006, 2007). The combination is an
#'     extension (ADR-027), validated by a simulation study (section Validation). With heavy truncation a
#'     fit may fail to converge when the fitted sum of the incidences reaches 1 just after the entry time
#'     of a subject with an event (the likelihood is not bounded there); such fits are flagged.}
#'   \item{Case weights and clusters}{\code{weights} multiply the log contributions. \code{robust = TRUE},
#'     or \code{cluster(id)} in the formula, give the sandwich variance
#'     \eqn{H^{-1} (\sum_c U_c U_c^\top) H^{-1}} over the clusters \eqn{c} (Lin and Wei 1989; Therneau and
#'     Grambsch 2000, Sec. 7.2).}
#'   \item{Strata}{\code{strata(g)} gives every level of \code{g} its own baseline parameters for every
#'     cause (each stratum has its own baseline incidence and, for families with a plateau, its own
#'     plateau); the effects of the covariates and \eqn{\alpha} are common to the strata. The baseline
#'     parameters of the first level are the reference, and the other levels shift them
#'     (terms \code{"<parameter>:strata(g)=<level>"}).}
#'   \item{Offsets}{\code{offset(o)} in the formula adds \eqn{o_i} to the linear predictor of every cause;
#'     \code{cause_offset} adds offsets to single causes (ADR-026). \code{predict()} and
#'     \code{\link{cif_data}} need the offset variables in \code{newdata}; the typical-profile curves use
#'     the sample mean of the offsets.}
#'   \item{Time-varying effects}{with a spline baseline, \code{tvc = ~ x} lets the effect of \code{x} change
#'     with time: \code{x} acts on the spline coefficients \eqn{\gamma_1, \gamma_2, \ldots} of the
#'     baseline (terms \code{"gamma1:x"}, ...), the interaction of \code{x} with the spline of
#'     \eqn{\log t} on the knots of the baseline (Mozumder, Rutherford and Lambert 2018, eq. 21). The
#'     coefficient of \code{x} is then no longer the effect at every time; compare the curves with
#'     \code{\link{cif_plot}}.}
#' }
#' \strong{Weighted estimator.} The log-likelihood is
#' \eqn{\sum_r w_r [d_r \log \lambda_1(t_r) - \{\Lambda_1(t_r) - \Lambda_1(s_r)\}]} over rows \eqn{(s_r, t_r]} with
#' \eqn{\Lambda_1 = -\log(1 - F_1)}: one row \eqn{(e_i, X_i]} of weight \eqn{v_i} (the case weight) for every subject
#' without a competing event, and for a subject with a competing event at \eqn{X_i} rows from \eqn{X_i} to the largest
#' observed time, cut at every jump of the weight \eqn{v_i W(t) / W(X_i-)} (Fine and Gray 1999, sec. 3; Geskus 2011).
#' \describe{
#'   \item{Weights}{without entry \eqn{W = G}, the Kaplan-Meier estimate of the censoring distribution (failures before
#'     censorings at a tie). With delayed entry, \code{entry_weights = "zhang"} (default) uses
#'     \eqn{W(t) = b(t) / S(t-)}, with \eqn{b(t)} the weighted number at risk and \eqn{S} the left-truncated
#'     product-limit estimate of the time to any event (Zhang, Zhang and Fine 2011, eq. 5), and \code{"geskus"}
#'     \eqn{W(t) = G(t-) H(t)}, with \eqn{H} the product-limit estimate of the entry distribution in reversed time
#'     (Geskus 2011). The two give the same estimates unless the set of subjects at risk empties at some time while
#'     other subjects enter later; then the entry distribution cannot be estimated across that time and the two are
#'     different estimators, as in \code{\link{fg}}. At a tie of a censoring and an event the \code{"geskus"}
#'     estimate of \eqn{G} counts the events before the censorings (as without entry), whereas \code{fg()} counts
#'     them in the risk set of the censoring; the two coincide without such ties.}
#'   \item{Censoring groups and models}{\code{censoring_strata} (default: the model strata) estimates the weights
#'     within groups; what remains of the weight at the last observation of a group ends there.
#'     \code{censoring = ~ z} replaces \eqn{G} by a Cox model of the censoring time, one Breslow
#'     baseline per group (Fine and Gray 1999, sec. 4; Scheike and Zhang 2011); with delayed entry every row then
#'     starts at 0 with the case weight \eqn{1 / H(Y_i \mid z_i)}, \eqn{H} the entry distribution, marginal or from
#'     \code{truncation = ~ z} (Vakulenko-Lagun et al. 2022), exactly as in \code{\link{fg}}; the nuisance fits are
#'     those of \code{fg()} (\code{fit@cens_coefficients}, \code{fit@trunc_coefficients}).}
#'   \item{Case weights, clusters, strata, offsets and time-varying effects}{as for the joint estimator, for the cause
#'     of interest.}
#'   \item{Standard errors}{\code{variance = "ipcw"} is the infinitesimal jackknife of every case weight with every
#'     estimated weight recomputed (Kaplan-Meier estimates, the entry distribution, the Cox models), summed over the
#'     clusters: \eqn{H^{-1} \{v_k s_k + \sum_r (\partial w_r / \partial v_k) s_r\}}. Without entry, groups and
#'     models it is the correction of Fine and Gray (1999, sec. 3.2); with them it is an extension of the device of
#'     Zhang, Zhang and Fine (2011, App. B) and Bellach et al. (2020, Suppl. S1) to the parametric likelihood (ADR-028),
#'     validated by a numerical jackknife and a simulation study (section Validation). \code{"robust"} treats the
#'     weights as known.}
#' }
#' \strong{Constrained estimator.} With delayed entry every contribution of the likelihood of Shi, Cheng and Jeong
#' (2013, eq. 5 and 7) (a cause 1 event, a competing event, a censored time) is divided by
#' \eqn{S(e_i) = 1 - F_1(e_i \mid z_i) - \{1 - F_1(\infty \mid z_i)\} \sum_k \pi_k(z_i) G_k(e_i)}, the censored
#' term at the entry time; the authors name left truncation as a direct extension without a formula, and the conditioning
#' is that of Klein and Moeschberger (2003, Sec. 3.5), as for the joint model (an extension, ADR-029, validated by a
#' simulation study; section Validation). Case weights multiply the log contributions; \code{robust = TRUE} or
#' \code{cluster(id)} give the sandwich over the clusters (Lin and Wei 1989), and \code{fit@vcov_model} keeps the inverse
#' information. Without these options the fit is the same as in earlier versions.
#' @section Interpreting the coefficients:
#' \describe{
#'   \item{PH link}{\eqn{e^\beta} is a \strong{subdistribution hazard ratio}, read as in
#'     \code{\link{fg}}: its direction is that of the effect on the cumulative incidence.}
#'   \item{PO link}{\eqn{e^\beta} is an \strong{odds ratio of the cumulative incidence}: the odds
#'     \eqn{F_k(t)/\{1 - F_k(t)\}} are multiplied by \eqn{e^\beta} at every time. OR 1.8 means 80\%
#'     higher odds of having had the event by any time.}
#'   \item{GOR link}{\eqn{\alpha} between the two; the effect is on the scale
#'     \eqn{\log[\{(1 - F)^{-\alpha} - 1\}/\alpha]}. Test PH or PO against it with \code{\link{link_test}}, compare
#'     links with \code{AIC()}, and report the effect on the incidence itself.}
#'   \item{Baseline parameters}{describe the incidence at \eqn{z = 0}; centre continuous covariates
#'     so that this is a typical subject.}
#'   \item{Shares (constrained model, three or more causes)}{\code{share_} coefficients of cause
#'     \eqn{k}: \eqn{e^{\delta}} is an \strong{odds ratio of failing from cause \eqn{k} rather than
#'     from the reference competing cause}, among subjects who do not fail from the cause of interest;
#'     \code{share_(Intercept)} is that log odds at \eqn{z = 0}. The effect of a covariate on the
#'     incidence of a competing cause combines its effect on the cause of interest (through
#'     \eqn{1 - F_1(\infty \mid z)}) and on the share; \code{predict()} gives the incidences.}
#'   \item{Time ratios (constrained model, \code{timing})}{\code{time_} coefficients of cause
#'     \eqn{k}: \eqn{e^{\eta}} is a \strong{time ratio}: among subjects who fail from cause \eqn{k},
#'     a one-unit increase of the covariate multiplies the time to the event by \eqn{e^{\eta}}
#'     (TR > 1: later events). It does not change how many fail from cause \eqn{k} in the long run.}
#'   \item{Shape effects (\code{shape})}{\code{shape_} coefficients: \eqn{e^{\zeta}} multiplies the
#'     shape parameter of \eqn{G_k} (\eqn{\kappa} for the Weibull and log-logistic forms,
#'     \eqn{\sigma} for the log-normal form, the steepness for the modified logistic form).}
#' }
#' The long-term incidence \code{predict(fit, newdata, times = Inf)} is often the most useful
#' summary with plateau families. A sentence for a report: \emph{"In a direct Gompertz model for
#' the cumulative incidence of relapse (proportional odds), treatment reduced the odds of relapse by
#' 35\% (OR 0.65, 95\% CI 0.48 to 0.88); the predicted long-term incidence was 28\% versus 37\%."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{The baseline family fits}{\code{plot(fit)} and \code{cif_plot(fit, type = "unadjusted")}
#'     compare the fitted incidences with the non-parametric \code{\link{aj}} estimate; compare
#'     families and links with \code{AIC()} (joint fits; for weighted fits, the pseudo-likelihood); test the PH or PO link
#'     against the generalized odds-rate link with \code{\link{link_test}} (fits with \code{link = "GOR"}).}
#'   \item{A plateau for plateau families}{without one in the data, \eqn{F_k(\infty)} is not
#'     identified; such fits are flagged as not converged.}
#'   \item{Joint estimation models every cause}{a wrong model for one cause can bias the other;
#'     the weighted estimator avoids this for the cause of interest.}
#'   \item{Weights of the weighted estimator}{the censoring (and, with delayed entry, the entry) times do not depend
#'     on the event times; their distribution is the same within each censoring group, or follows the Cox model given by
#'     \code{censoring} (and \code{truncation}). When censoring depends on a covariate, give it in \code{censoring} or
#'     \code{censoring_strata}; compare with \code{\link{fg}} fitted with the same weights.}
#'   \item{Delayed entry}{the entry times are independent of the event times given the covariates (all estimators). Fits
#'     that ignore the entry times are biased (section Validation).}
#'   \item{Small samples, constrained model}{with \eqn{n \le 500} and many parameters (three causes, Weibull \eqn{G_k},
#'     \code{timing}) the Wald intervals of the shape parameters of \eqn{G_k}, of \eqn{\rho} and of the time ratios can
#'     cover 89 to 93\%, with or without delayed entry; bootstrap intervals or fewer parameters are then safer.}
#' }
#' @section Messages and common problems:
#' \itemize{
#'   \item "no events" or "no events of cause ...": the cause of interest (or, with
#'     \code{estimation = "constrained"}, a competing cause) has no events in the data.
#'   \item "unknown baseline: ...": the family names are listed in the message.
#'   \item "no events of cause ...; number the causes of the data 1, 2, ... without a gap": the joint estimator models every
#'     cause up to the largest status. "weights: the events of cause ... have the weight 0": the cause has no information left.
#'   \item A warning that a covariate "lies far from 0 in the data": see Baseline families; use for example \code{I(year - 2000)}.
#'   \item "estimation = "constrained" needs at least two causes" and "... needs a baseline with a
#'     plateau (not weibull or spline)": the constrained estimator models the competing causes through
#'     distributions with a plateau.
#'   \item "timing and shape ... are for estimation = "constrained"" and "... must also be a term of
#'     the model formula": covariates of the time distributions are a subset of the model covariates.
#'   \item "interval-censored data (Interval()) are fitted with estimation = "joint"".
#'   \item A warning "cause ...: ... events for the ... parameters of its time distribution" means that
#'     a competing cause has too few events for its distribution; choose a simpler family with
#'     \code{cond}.
#'   \item A warning "the variance with the censoring term could not be computed; the robust variance is
#'     used": the weighted estimator fell back to the sandwich variance without the censoring term.
#'   \item A fit flagged as not converged usually means that the data show no plateau for a plateau
#'     family (see the assumptions above): try \code{baseline = "weibull"} or \code{"spline"}. With
#'     delayed entry and heavy truncation it can also mean that the fitted sum of the incidences reaches 1
#'     just after the entry time of a subject with an event: try \code{constraint = TRUE}, a baseline with
#'     a plateau, or fewer parameters.
#'   \item With \code{estimation = "constrained"}, \dQuote{information matrix not positive definite} is followed by the
#'     parameters of the time distribution of the other causes with their estimates. A value far from the
#'     others (the steepness \code{c} of the modified logistic of \code{cond = "logistic"} running to a large
#'     negative number) means that the likelihood is flat there, which happens when the other causes have a timing
#'     close to exponential: try \code{cond = "weibull"} (or \code{"loglogistic"}, \code{"lognormal"}). No
#'     threshold is applied: the estimates are shown, not judged.
#'   \item "strata() is available with estimation = "joint" or "weighted" only" (and the same for \code{tvc}): the
#'     constrained model has no stratified baseline or time-varying effects; its time distributions take covariates
#'     through \code{timing} and \code{shape}. "offset() and cause_offset are not available with estimation =
#'     "constrained"".
#'   \item "censoring_strata, entry_weights, censoring, truncation ... are for estimation = "weighted"": the joint and
#'     constrained estimators have no censoring or entry weights.
#'   \item "robust = TRUE is for estimation = "joint" or "constrained"": with the weighted estimator use \code{variance}.
#'   \item "cause_offset: with estimation = "weighted" only cause ... is modelled" and the same for \code{tvc}: an
#'     offset or time-varying effect of another cause has no parameter to act on.
#'   \item "truncation = ~ ... needs delayed entry", "truncation = ~ ... needs a censoring model as well",
#'     "censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet",
#'     "the Cox model for the censoring time did not converge": as in \code{\link{fg}}.
#'   \item "tvc: time-varying effects need baseline = "spline"", "tvc: ... must also be a term of the
#'     model formula".
#'   \item "newdata must contain the variables of offset(...)" and "newdata does not have the strata
#'     variable(s)": predictions of a model with offsets or strata need those variables.
#'   \item "weights must be finite and non-negative", "weights must have one value per row of data".
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
#'     \code{BIC}, \code{nobs}, \code{predict} (with \code{se = TRUE} for the delta-method standard errors;
#'     \code{type = "rmtl"} for the restricted mean time lost, every estimator and modifier),
#'     \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (= \code{\link{cif_plot}}), \code{formula},
#'     \code{model.matrix}, \code{update}, \code{anova} for the full-likelihood fits.}
#'   \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}}.}
#'   \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}}
#'     (a formula with \code{strata()} or \code{offset()} is fitted by the joint and weighted models and left out, with
#'     the reason, for the constrained model; \code{cluster()} is accepted by every direct model; delayed entry is
#'     refused by \code{compare_models()} with a message).}
#'   \item{Tests of the link}{\code{\link{link_test}} (joint and weighted fits with \code{link = "GOR"}; the constrained
#'     model has no \eqn{\alpha} and is refused).}
#'   \item{Cumulative-residual check}{\code{\link{cum_resid_test}} (joint fits with exact times: the score process over
#'     time for effects that change with follow-up; weighted and constrained fits are refused for now).}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{residuals()} (use \code{predict()} for the fitted cumulative incidence);
#'     \code{\link{ph_test}} and \code{\link{time_effects}}, which need a hazard model with a partial likelihood.}
#' }
#' @section Validation:
#' There is no other implementation of these models in R to compare with. The log-likelihoods,
#' scores and information matrices were checked against independent code and numerical
#' differentiation, and the fast evaluation of the weighted estimator against the direct
#' evaluation of every (subject, censoring time) pair to \eqn{10^{-9}}. In a Monte Carlo study of the
#' validation suite (\url{https://github.com/stats9/SurvX}, directory \code{validation}; 1000
#' replications, \eqn{n} = 200 to 1000, PH and PO links, all three estimators) the standard errors
#' matched the empirical standard deviation (ratio 0.93 to 1.04) and the 95\% intervals covered 93.2
#' to 95.8\%. On \eqn{n = 10000}, a joint fit takes about 0.6 s and a weighted fit 0.1 s.
#' The variance with the censoring term (\code{variance = "ipcw"}) agrees with an independent
#' implementation of the formula to \eqn{10^{-10}} for every baseline family and link, and with the
#' exact infinitesimal jackknife, the numerical derivative of the estimate with respect to case
#' weights with the Kaplan-Meier estimate recomputed, to the accuracy of the numerical derivative.
#' The constrained model with \eqn{K \ge 3} causes reproduces the two-cause model exactly for
#' \eqn{K = 2}; its log-likelihood agrees with independent code to \eqn{10^{-12}}, its score and
#' information with numerical differentiation to \eqn{10^{-9}}; in 300 simulated data sets with
#' three causes (\eqn{n = 800}) the bias of every parameter was below 0.01, the ratio of mean
#' standard error to empirical standard deviation 0.94 to 1.03, and the coverage of the 95\%
#' intervals 93.7 to 95.7\%.
#'
#' Joint model with delayed entry, weights, clusters, strata, offsets and time-varying effects: the
#' log-likelihood agrees with independent code written from the model definition to \eqn{10^{-11}},
#' the model and robust standard errors with numerical differentiation to \eqn{4 \times 10^{-6}}
#' (\eqn{10^{-3}} for an ill-conditioned spline fit, limited by the finite differences); integer weights
#' reproduce repeated rows to \eqn{10^{-15}} and an offset \eqn{b_0 z} moves the coefficient of \eqn{z}
#' by \eqn{b_0} to \eqn{10^{-11}}; without these options the results are identical, digit for digit,
#' to those of earlier versions. In a simulation study of delayed entry (1000 replications, PH and PO
#' links, \eqn{n} = 200 and 500, 26 to 54\% of the subjects truncated) the bias was at most 0.063, the
#' ratio of mean standard error to empirical standard deviation 0.93 to 1.05 and the coverage of the
#' 95\% intervals 93.5 to 97.2\%; ignoring the entry times gave coverage of 0 to 7\% for the
#' baseline parameters. No other package fits this model with delayed entry.
#'
#' Weighted estimator with delayed entry, weights, clusters, strata, offsets, time-varying effects, censoring groups and
#' censoring and entry models (ADR-028): without these options the estimates and log-likelihood equal those of earlier
#' versions to \eqn{10^{-9}} and the variances to \eqn{10^{-7}} (tests); the log-likelihood agrees with independent code
#' that builds the weighted rows explicitly to \eqn{2 \times 10^{-15}} (Kaplan-Meier weights, 48 scenarios, and data whose risk set
#' empties) and \eqn{1.2 \times 10^{-12}} (Cox models, 32 scenarios, nuisance models by \code{survival::coxph}); integer
#' weights reproduce repeated rows to \eqn{7 \times 10^{-14}}; the censoring and entry models equal those of
#' \code{\link{fg}}. The \code{"ipcw"} variance agrees with a numerical jackknife (every weight and Cox model refitted)
#' to \eqn{3 \times 10^{-9}} in nine settings. In a simulation study (1000 replications, Gompertz PH and PO, \eqn{n} = 200
#' and 500, 32 to 61\% truncated, both kinds of entry weights) the bias was at most 0.012, the ratio of the \code{"ipcw"}
#' standard error to the empirical standard deviation 0.93 to 1.00 and the coverage of the 95\% intervals 93.3 to 95.7\%;
#' 2 of 48 coverages were 93.3\% (PO link, \eqn{n} = 200): in small samples with the PO link the intervals can be slightly
#' too narrow. Ignoring the entry times gave coverage 0\% for the baseline parameters. No other package fits a
#' parametric subdistribution model with entry or covariate-dependent censoring weights; \code{\link{fg}} with the same
#' weights gives close regression coefficients.
#'
#' Constrained model with delayed entry, weights and clusters (ADR-029): the log-likelihood agrees with independent code
#' written from the model definition to \eqn{2.4 \times 10^{-14}}, the estimates to \eqn{10^{-6}} and the model and
#' robust variances to \eqn{2.5 \times 10^{-8}}; score and information agree with numerical differentiation to
#' \eqn{2 \times 10^{-6}}; integer weights reproduce repeated rows to \eqn{4 \times 10^{-12}}; without these options the
#' results are identical, digit for digit, to those of earlier versions. In a simulation study (1000 replications; two
#' causes with a logistic \eqn{G_2}, and three causes with Weibull \eqn{G_k} and a \code{timing} covariate; 26 to 70\%
#' truncated) the bias was at most 0.027 (\eqn{n} = 500) and 0.009 (\eqn{n} = 2000), the ratio of mean standard error
#' to empirical standard deviation 0.94 to 1.04, and the coverage of the 95\% intervals 91.5 to 95.9\% at \eqn{n} = 500
#' and 93.6 to 96.1\% at \eqn{n} = 2000 (model and robust variance); at \eqn{n} = 200 it was 89 to 96\%, the same with
#' and without truncation (see Assumptions). Ignoring the entry times gave coverage of 0 to 30\% for the baseline
#' parameters and those of \eqn{G_k}. No other package fits this model with delayed entry.
#'
#' Restricted mean time lost (\code{predict(type = "rmtl")}): the integral of the fitted incidence by Gauss-Legendre
#' quadrature, refined where the incidence rises steeply, agrees with \code{stats::integrate()} of the predicted incidence to \eqn{4 \times 10^{-15}} for 15 fits
#' (the three estimators, Gompertz, Weibull and spline baselines, PH, PO and GOR links, strata, offsets, time-varying
#' effects, entry and weights, two and three causes), and its delta-method standard error agrees with a numerical delta
#' method to \eqn{3 \times 10^{-9}} (relative). In data drawn from a GOR model (\eqn{n} = 2000 and 20000) the
#' weighted fit gave values within 1.7 standard errors of the true restricted mean time lost and within 0.004 of the
#' non-parametric \code{\link{rmtl}} at \eqn{n} = 20000. No other package computes it from these models.
#' @section Covariates of the time distributions:
#' In the constrained model the covariates act on the long-run risk of the cause of interest and on
#' the shares of the competing causes, but by default not on when the competing events occur. When
#' they do (older patients die of other causes sooner, for example), \code{timing} makes
#' \eqn{G_k} an accelerated failure time model,
#' \deqn{G_k(t \mid z) = G_{k0}\{t\, e^{-\eta_k^\top z}\},}
#' and \code{shape} lets the shape of \eqn{G_{k0}} depend on covariates as well. Every
#' \eqn{G_k(\cdot \mid z)} is a distribution function, so the incidences still add up to one at
#' infinity for every covariate value, and the long-run risks and shares keep their meaning; only the
#' timing of the competing events changes. The model without these covariates is nested in the model
#' with them: it is fitted first, and the fit with them starts from it, so its log-likelihood is never
#' lower; compare the two with \code{AIC()} or a likelihood ratio test. The parameters of \eqn{G_k}
#' describe \eqn{G_k} at zero values of its covariates; the fit itself uses centred covariates, which
#' does not change the estimates. Each time ratio or shape effect is a parameter of the time
#' distribution of one cause and is informed mainly by the events of that cause (and by
#' the censored subjects): a warning is given when a cause has fewer than 10 events per parameter of its time distribution. A shape
#' effect needs more events than a time ratio.
#'
#' Validation: the log-likelihood agrees with independent code written from the model definition to
#' \eqn{10^{-15}} for all four forms of \eqn{G_k}, the score and information with numerical
#' differentiation to \eqn{10^{-8}}, and the maximum and its covariance with a general-purpose
#' optimiser of the same likelihood; without these covariates the results are identical, digit for
#' digit, to those of the model without them. In simulations from the model (\eqn{n = 1000}, two to
#' four causes, time ratios and shape effects) the bias was below 0.26 standard deviations for every
#' parameter, the ratio of mean standard error to empirical standard deviation 0.83 to 1.06 (0.93 to
#' 1.10 with \eqn{n = 4000}) and the coverage of the 95\% intervals 91 to 97\%.
#' @section Interval-censored data:
#' When the time of the event is only known to lie between two visits but its type is known
#' (\code{\link{Interval}(left, right, cause = )}), the joint likelihood uses
#' \eqn{F_k(R) - F_k(L)} for an event of cause \eqn{k} in \eqn{(L, R]} (\eqn{F_k(R)} when
#' \eqn{L = 0}), \eqn{1 - \sum_k F_k(L)} for a subject event-free at the last visit \eqn{L} and the
#' density for exact times (Hudgens, Satten and Longini 2001 for the likelihood; the direct parametric
#' models of Jeong and Fine 2006, 2007 for \eqn{F_k}). Only \code{estimation = "joint"} is available
#' (the weighted and constrained estimators need exact times). The fit starts from the fit to the
#' midpoints of the intervals. Predictions, \code{estimates()} and \code{\link{cif_plot}} work as
#' usual; the Aalen-Johansen reference and the numbers at risk are not drawn, as they are not defined
#' for these data.
#' @return
#' An S7 object of class \code{DirectCIFFit}. Coefficients are named \code{"<cause>:<term>"};
#' \code{fit@diagnostics} reports how many subjects have fitted incidences adding up to more than 1.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)}, \code{summary(fit)} \tab effects per cause (sHR or OR) with intervals,
#'     baseline parameters, \code{Reading:} lines \cr
#'   \code{\link{estimates}(fit)}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik},
#'     \code{AIC}, \code{BIC}, \code{nobs} \tab extractors \cr
#'   \code{predict(fit, newdata, times, cause)} \tab cumulative incidence; \code{times = Inf} gives
#'     the long-term incidence \cr
#'   \code{predict(fit, newdata, times, cause, type = "rmtl")} \tab restricted mean time lost to the cause up to
#'     each of \code{times}, \eqn{\int_0^\tau F_k(t \mid z)\,dt} (Conner and Trinquart 2021), with delta-method
#'     standard errors (\code{se = TRUE}) \cr
#'   \code{plot(fit)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative incidence
#'     curves \cr
#' }
#' @references
#' Jeong J-H, Fine JP (2006) Direct parametric inference for the cumulative incidence function.
#' J R Stat Soc C 55:187-200.
#'
#' Jeong J-H, Fine JP (2007) Parametric regression on cumulative incidence function.
#' Biostatistics 8:184-196.
#'
#' Cheng Y (2009) Modeling cumulative incidences of dementia and dementia-free death using a novel
#' three-parameter logistic function. Int J Biostat 5(1), Article 29.
#'
#' Shi H, Cheng Y, Jeong J-H (2013) Constrained parametric model for simultaneous inference of two
#' cumulative incidence functions. Biom J 55:82-96.
#'
#' Larson MG, Dinse GE (1985) A mixture model for the regression analysis of competing risks data.
#' J R Stat Soc C 34:201-211.
#'
#' Haile SR, Jeong J-H, Chen X, Cheng Y (2016) A 3-parameter Gompertz distribution for survival data
#' with competing risks, with an application to breast cancer data. J Appl Stat 43:2239-2253.
#'
#' Royston P, Parmar MKB (2002) Flexible parametric proportional-hazards and proportional-odds
#' models for censored survival data. Stat Med 21:2175-2197.
#'
#' Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
#' J Am Stat Assoc 94:496-509.
#'
#' Geskus RB (2011) Cause-specific cumulative incidence estimation and the Fine and Gray model under
#' both left truncation and right censoring. Biometrics 67:39-49.
#'
#' Lambert PC, Wilkes SR, Crowther MJ (2017) Flexible parametric modelling of the cause-specific
#' cumulative incidence function. Stat Med 36:1429-1446.
#'
#' Mozumder SI, Rutherford MJ, Lambert PC (2018) Direct likelihood inference on the cause-specific
#' cumulative incidence function: a flexible parametric regression modelling approach.
#' Stat Med 37:82-97.
#'
#' Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
#' 2nd ed. Springer, New York.
#'
#' Zhang X, Zhang MJ, Fine J (2011) A proportional hazards regression model for the subdistribution with right
#' censored and left truncated competing risks data. Stat Med 30:1933-1951.
#'
#' Bellach A, Kosorok MR, Gilbert PB, Fine JP (2020) General regression model for the subdistribution of a competing
#' risk under left-truncation and right-censoring. Biometrika 107:949-964.
#'
#' Scheike TH, Zhang MJ (2011) Analyzing competing risk data using the R timereg package. J Stat Softw 38(2):1-15.
#'
#' Vakulenko-Lagun B, Qian J, Chiou SH, Wang N, Betensky RA (2022) Nonparametric estimation of the survival
#' distribution under covariate-induced dependent truncation. Biometrics 78:1390-1401.
#'
#' Lin DY, Wei LJ (1989) The robust inference for the Cox proportional hazards model. J Am Stat
#' Assoc 84:1074-1078.
#'
#' Therneau TM, Grambsch PM (2000) Modeling Survival Data: Extending the Cox Model. Springer,
#' New York.
#'
#' Conner SC, Trinquart L (2021) Estimation and modeling of the restricted mean time lost in the presence of competing
#' risks. Stat Med 40:2177-2196.
#'
#' All references: \code{sx_references("directcif")}.
#' @seealso
#' \code{\link{Interval}}, \code{\link{turnbull}};
#' \code{\link{fg}} (semi-parametric Fine-Gray), \code{\link{csc}}, \code{\link{aj}},
#' \code{\link{cif_plot}}, \code{\link{predict.SurvX}}, \code{\link{link_test}}, \code{\link{cum_resid_test}}.
#' @examples
#' set.seed(2)
#' n <- 400
#' d <- data.frame(x = rbinom(n, 1, 0.5))
#' t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#'
#' ## 1. joint Gompertz model for both causes, proportional subdistribution hazards
#' fit <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH")
#' fit
#' predict(fit, data.frame(x = 0:1), times = c(1, 2, Inf))    # Inf: long-term incidence
#' # time lost to cause 1
#' predict(fit, data.frame(x = 0:1), times = c(2, 4), type = "rmtl", se = TRUE)
#'
#' ## 2. proportional odds, and comparison of the links
#' fpo <- directcif(Event(time, status) ~ x, d, link = "PO")
#' AIC(fit, fpo)
#'
#' ## 3. cause 1 alone, without a model for cause 2
#' directcif(Event(time, status) ~ x, d, estimation = "weighted", cause = 1)
#'
#' ## 4. two causes whose incidences add up to one at infinity
#' fc <- directcif(Event(time, status) ~ x, d, estimation = "constrained", cause = 1, cond = "weibull")
#' nd <- data.frame(x = 0:1)
#' predict(fc, nd, times = Inf, cause = 1) + predict(fc, nd, times = Inf, cause = 2)
#'
#' ## 5. three causes: the competing causes share the remaining long-run risk
#' d3 <- d
#' d3$status[d3$status == 2 & runif(n) < 0.4] <- 3
#' f3 <- directcif(Event(time, status) ~ x, d3, estimation = "constrained", cause = 1,
#'                 cond = "weibull")
#' f3
#' rowSums(sapply(1:3, function(k) predict(f3, nd, times = Inf, cause = k)))
#'
#' ## 6. x also changes when the competing events occur (time ratio of cause 2 and 3 events)
#' f4 <- directcif(Event(time, status) ~ x, d3, estimation = "constrained", cause = 1,
#'                 cond = "weibull", timing = ~ x)
#' f4
#' AIC(f3, f4)
#'
#' ## 7. delayed entry, strata and a robust variance over clusters (joint model)
#' d$entry <- runif(n, 0, 0.3) * (d$time > 0.3)
#' d$g <- rep(c("a", "b"), length.out = n); d$id <- rep(seq_len(n / 4), 4)
#' fe <- directcif(Event(time, status, entry = entry) ~ x + strata(g) + cluster(id), d)
#' fe
#' predict(fe, data.frame(x = 0:1, g = "b"), times = 2)
#'
#' ## 8. a time-varying effect of x on cause 1 (spline baseline)
#' ft <- directcif(Event(time, status) ~ x, d, baseline = "spline", tvc = list("1" = ~ x))
#' cif_plot(ft, newdata = data.frame(x = 0:1), cause = 1, risk.table = FALSE)
#'
#' ## 9. cause 1 alone with delayed entry, censoring groups and clusters (weighted estimator)
#' fw <- directcif(Event(time, status, entry = entry) ~ x + cluster(id), d, estimation = "weighted",
#'                 censoring_strata = ~ g, entry_weights = "geskus")
#' fw
#' directcif(Event(time, status) ~ x, d, estimation = "weighted", censoring = ~ x)   # censoring model
#'
#' ## 10. the constrained model with delayed entry, case weights and clusters
#' d$w <- rep(1:2, length.out = n)
#' fce <- directcif(Event(time, status, entry = entry) ~ x + cluster(id), d,
#'                  estimation = "constrained", cond = "weibull", weights = d$w)
#' fce
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
directcif <- function(formula, data, baseline = "gompertz", link = "PH",
                      estimation = c("joint", "weighted", "constrained"), cause = 1L,
                      cond = c("logistic", "weibull", "loglogistic", "lognormal"), timing = NULL, shape = NULL,
                      df = 3L, knots = NULL,
                      constraint = FALSE, censoring_grid = 0L, variance = c("ipcw", "robust", "model"),
                      weights = NULL, robust = FALSE, cause_offset = NULL, tvc = NULL,
                      censoring_strata = NULL, entry_weights = c("zhang", "geskus"), censoring = NULL, truncation = NULL,
                      init = NULL, max_iter = 500L, tol = 1e-10) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  estimation <- match.arg(estimation); variance <- match.arg(variance)
  ew_given <- !missing(entry_weights); entry_weights <- match.arg(entry_weights)
  cond <- if (missing(cond)) "logistic"
          else {
            k <- if (is.character(cond) && length(cond)) pmatch(cond, names(.cond_codes), duplicates.ok = TRUE) else NA
            if (anyNA(k)) stop("cond must be one of ", paste0('"', names(.cond_codes), '"', collapse = ", "), ", one for all competing causes or one per competing cause", call. = FALSE)
            names(.cond_codes)[k]
          }
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) stop("robust must be TRUE or FALSE", call. = FALSE)
  words <- is.character(baseline) || is.list(baseline) && !is.data.frame(baseline) && all(vapply(baseline, function(b) is.character(b) && length(b) == 1L, NA))
  if (!words) stop("baseline must be the name of a baseline (", paste(names(.base_codes), collapse = ", "), "), or one name per cause", call. = FALSE)
  baseline <- as.character(unlist(baseline))
  if (is.data.frame(link) || !(is.character(link) || is.numeric(link) || is.list(link)))
    stop("link must be \"PH\", \"PO\", \"GOR\" or a number, one value for all causes or one per cause", call. = FALSE)
  if (isTRUE(constraint) && estimation != "joint") stop("constraint = TRUE is used only with estimation = \"joint\"", call. = FALSE)
  if (is.data.frame(tvc)) stop("tvc must be a one-sided formula such as ~ x, or a list of them named by the causes, such as list(\"1\" = ~ x)", call. = FALSE)
  if (!is.character(link)) for (l in link) .parse_link(l)
  if (missing(data)) data <- environment(formula)
  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "directcif()", interval_ok = TRUE, specials_ok = TRUE, offset_ok = TRUE)
  K <- max(f$status)
  co <- if (K >= 1L) .sx_cause_offsets(cause_offset, data, f, K) else list(values = NULL, formulas = NULL)
  mods <- list(w = .par_weights(weights, .sx_frame_rows(f, data), if (is.data.frame(data)) nrow(data)), robust = robust, co = co, tvc = tvc)
  .dc_check_causes(f$status, mods$w, K, if (estimation == "joint") NULL else cause)
  if (estimation == "weighted") {
    mods$cens <- .dc_cens_args(f, data, censoring_strata, censoring, truncation, entry_weights)
    .dc_check_weighted_args(mods, as.integer(cause))
  } else {
    given <- c(censoring_strata = !is.null(censoring_strata), entry_weights = ew_given, censoring = !is.null(censoring),
               truncation = !is.null(truncation))
    if (any(given))
      stop(paste(names(given)[given], collapse = ", "), if (sum(given) > 1L) " are" else " is", " for estimation = \"weighted\" ",
           "(the weights of the censoring and entry distributions); the ", estimation, " estimator has no such weights", call. = FALSE)
  }
  .directcif_core(cl, f, baseline, link, estimation, as.integer(cause), cond, df, knots, constraint, censoring_grid, init, max_iter, tol,
                  variance = variance, timing = timing, shape = shape, mods = mods)
}

# The causes of the data: 1, 2, ..., K without a gap for the models of all causes (cause NULL, or the constrained model, which checks
# its competing causes itself), and events with a positive weight
.dc_check_causes <- function(status, w, K, cause) {
  if (K < 1L) return(invisible())                                     # "no events" follows
  if (!is.null(cause) && !(is.numeric(cause) && length(cause) == 1L && is.finite(cause) && cause >= 1 && cause == trunc(cause)))
    stop("cause must be a whole number, 1 or larger", call. = FALSE)
  want <- if (is.null(cause)) seq_len(K) else as.integer(cause)
  gone <- setdiff(want, status)
  if (length(gone))
    stop("no events of cause ", paste(gone, collapse = ", "), if (is.null(cause)) "; number the causes of the data 1, 2, ... without a gap", call. = FALSE)
  gone <- if (is.null(w)) integer(0) else setdiff(want, status[w > 0])
  if (length(gone)) stop("weights: the events of cause ", paste(gone, collapse = ", "), " have the weight 0", call. = FALSE)
}

# One value for all causes, one per cause, never another number of them (baseline and link)
.dc_per_cause <- function(v, K, what) {
  if (!length(v) %in% c(1L, K))
    stop(what, " must be one ", if (what == "link") "value" else "name", " for all causes or one per cause (", K, " causes here), not ", length(v),
         if (what == "link") " values" else " names", call. = FALSE)
}

# The knots of a spline baseline of one cause
.dc_knots_ok <- function(z) is.numeric(z) && length(z) >= 2L && all(is.finite(z)) && !is.unsorted(z, strictly = TRUE)

# A baseline given as an incidence (the mixtures, the modified logistic) describes subjects with all covariates 0 and changes its form when a
# covariate is measured from another origin: a covariate far from 0 (a calendar year) makes it an extrapolation. Nothing is changed here;
# the other baselines absorb the shift, and the core centres them (core/include/survcore/direct_centre.hpp).
.dc_far_origin <- function(f, baseline) {
  b <- setdiff(baseline, c("gompertz", "gompertz3", "weibull", "spline"))
  if (!length(b) || !ncol(f$X)) return(invisible())
  r <- .C("SX_far_columns", nrow(f$X), ncol(f$X), .rm(f$X), far = integer(ncol(f$X)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "origin of the covariates")
  if (any(r$far == 1L))
    warning("baseline \"", b[1L], "\" is the incidence of a subject with every covariate equal to 0, and ", paste(colnames(f$X)[r$far == 1L], collapse = ", "),
            " lies far from 0 in the data (mean above 16 standard deviations): the fit depends on this origin and can be poor; centre the covariate, ",
            "for example I(year - 2000)", call. = FALSE)
  invisible()
}

# Refusals of the modifiers of the constrained model: it takes entry, weights, robust and clusters (ADR-029, step 7 of
# docs/PARAM_DIRECT_SIGNATURES.md) and never an offset (ADR-026); strata and time-varying effects are not part of the model (its
# time distributions have the arguments timing and shape instead); the joint and weighted estimators take them all (ADR-027, ADR-028)
.dc_refuse_mods <- function(f, mods, estimation) {
  if (estimation == "constrained" && (!is.null(f$offset) || !is.null(mods$co$values)))
    stop("offset() and cause_offset are not available with estimation = \"constrained\" (decision of 2026-12-03); ",
         "use estimation = \"joint\"", call. = FALSE)
  have <- c(`strata()` = !is.null(f$strata), tvc = !is.null(mods$tvc))
  if (!any(have)) return(invisible(NULL))
  stop(paste(names(have)[have], collapse = ", "), if (sum(have) > 1L) " are" else " is",
       " available with estimation = \"joint\" or \"weighted\" only; the constrained model has no stratified baseline or ",
       "time-varying effects (its time distributions G_k take covariates through timing and shape)", call. = FALSE)
}

# The columns V that act on the baseline parameters, and their flags vuse ((sum_k nbase_k) x nv, rows cause by cause,
# baseline parameter by parameter): stratum indicators on every baseline parameter of every cause (each stratum has its own
# baseline, the effects and alpha are common; ADR-027 item 3, Q3 (a)); time-varying effects of a spline baseline act on
# gamma_1, gamma_2, ..., the interaction of the covariate with the spline of log t on the knots of the baseline (Mozumder,
# Rutherford and Lambert 2018, eq. 21; ADR-027 item 4, Q4 (a)). gamma_0 is left out because a shift of gamma_0 by x zeta is
# the main effect x beta (not identified).
.dc_vlayout <- function(f, baseline, nb, tvc) {
  K <- length(baseline)
  S <- if (length(f$strata_levels) > 1L) .par_strata_cols(f$strata, f$strata_levels, f$strata_vars) else NULL
  tv <- .dc_tvc(tvc, f, baseline)
  cols <- if (is.null(tv)) integer(0) else sort(unique(unlist(tv$cols)))
  Tm <- if (length(cols)) f$X[, cols, drop = FALSE] else NULL
  if (!is.null(Tm)) attr(Tm, "assign") <- NULL
  V <- cbind(Tm, S)
  if (is.null(V)) return(list(V = NULL, vuse = NULL, S = NULL, tvc = NULL))
  vuse <- matrix(0L, sum(nb), ncol(V))
  r0 <- 0L
  for (k in seq_len(K)) {
    rows <- r0 + seq_len(nb[k])
    if (!is.null(S)) vuse[rows, length(cols) + seq_len(ncol(S))] <- 1L
    if (!is.null(tv) && length(tv$cols[[k]])) vuse[rows[-1L], match(tv$cols[[k]], cols)] <- 1L
    r0 <- r0 + nb[k]
  }
  list(V = V, vuse = vuse, S = S, tvc = if (is.null(tv)) NULL else list(spec = tvc, cols = cols, by_cause = tv$cols),
       role = c(rep("tvc", length(cols)), rep("strata", if (is.null(S)) 0L else ncol(S))))
}

# tvc: a one-sided formula (every cause) or a list of them named by the causes; spline baseline only (no source gives
# time-varying effects for the other families). Returns the columns of X of every cause, or NULL.
.dc_tvc <- function(tvc, f, baseline) {
  if (is.null(tvc)) return(NULL)
  K <- length(baseline)
  if (!ncol(f$X)) stop("tvc needs covariates in the model formula", call. = FALSE)
  by <- vector("list", K)
  if (inherits(tvc, "formula")) {
    for (k in seq_len(K)) by[[k]] <- .cond_columns(tvc, f, "tvc")
  } else {
    if (!is.list(tvc) || is.null(names(tvc)) || any(!nzchar(names(tvc))))
      stop("tvc must be a one-sided formula such as ~ x, or a list of them named by the causes, such as list(\"1\" = ~ x)",
           call. = FALSE)
    j <- suppressWarnings(as.integer(names(tvc)))
    if (anyNA(j) || any(as.character(j) != names(tvc)) || any(j < 1L | j > K))
      stop("tvc: the names must be causes of the data (1, ..., ", K, ")", call. = FALSE)
    if (anyDuplicated(j)) stop("tvc: a cause is named twice", call. = FALSE)
    for (i in seq_along(tvc)) by[[j[i]]] <- .cond_columns(tvc[[i]], f, "tvc")
  }
  for (k in seq_len(K)) if (length(by[[k]]) && baseline[k] != "spline")
    stop("tvc: time-varying effects need baseline = \"spline\" (cause ", k, " has baseline \"", baseline[k], "\"); ",
         "they are the interaction of a covariate with the spline of log time", call. = FALSE)
  if (!any(lengths(by))) return(NULL)
  list(cols = by)
}

# the offset matrix n x K of a joint fit: shared offset() plus the cause_offset of each cause (sums in the core), or NULL
.dc_offset_matrix <- function(shared, cause_vals, n, K) {
  if (is.null(shared) && is.null(cause_vals)) return(NULL)
  O <- matrix(0, n, K)
  for (k in seq_len(K)) {
    v <- .off_total(shared, if (is.null(cause_vals)) NULL else cause_vals[[k]])
    if (!is.null(v)) O[, k] <- v
  }
  O
}

# one call of sc_directcif_fit2: times time (and time2 for intervals), modifiers of .directcif_core. wt: NULL for the joint
# fit (estimation 0); for the weighted fit (estimation 1) list(interest, group, cz, tz, geskus, grid) with the censoring
# groups (0-based codes or NULL), the covariates of the censoring and entry models (matrices or NULL), the kind of entry
# weights and the grid of the censoring distribution
.dc_fit2 <- function(n, p, K, time, time2, status, X, entry, w, O, lay, alpha_free, alpha_value, code, nk, kn, constraint, cl, ncl,
                     robust, init, P, max_iter, tol, what, wt = NULL) {
  nv <- if (is.null(lay$V)) 0L else ncol(lay$V)
  pc <- if (is.null(wt$cz)) 0L else ncol(wt$cz)
  pt <- if (is.null(wt$tz)) 0L else ncol(wt$tz)
  r <- .C("SX_direct_fit2", as.integer(n), as.integer(p), as.integer(K),
          as.integer(!is.null(wt)), as.integer(if (is.null(wt)) 0L else wt$interest),
          as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry), as.double(time),
          as.integer(!is.null(time2)), if (is.null(time2)) double(1) else as.double(time2), as.integer(status), .rm(X),
          as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(!is.null(O)), if (is.null(O)) double(1) else .rm(O),
          as.integer(nv), if (nv) .rm(lay$V) else double(1), if (nv) as.integer(t(lay$vuse)) else integer(1),
          as.integer(alpha_free), as.double(alpha_value), as.integer(code), as.integer(nk), as.double(unlist(kn)),
          as.integer(isTRUE(constraint)),
          as.integer(!is.null(wt$group)), if (is.null(wt$group)) integer(1) else as.integer(wt$group),
          as.integer(pc > 0L), as.integer(pc), if (pc) .rm(wt$cz) else double(1),
          as.integer(pt), if (pt) .rm(wt$tz) else double(1), as.integer(isTRUE(wt$geskus)), as.integer(if (is.null(wt)) 0L else wt$grid),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(ncl),
          as.integer(!is.null(init)), if (is.null(init)) double(P) else as.double(init), as.integer(max_iter), as.double(tol),
          as.integer(robust), theta = double(P), var = double(P * P), var_robust = double(if (robust) P * P else 1L),
          as.integer(!is.null(wt)), var_analytic = double(if (is.null(wt)) 1L else P * P),
          cens_beta = double(max(pc, 1L)), cens_var = double(max(pc * pc, 1L)),
          trunc_beta = double(max(pt, 1L)), trunc_var = double(max(pt * pt, 1L)),
          info_d = double(3), info_i = integer(4), as.integer(is.null(wt)), diag = double(5), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  if (!is.null(wt) && r$rc == -4L)
    stop(what, ": the Cox model for the ", if (pt) "censoring or entry" else "censoring", " time did not converge", call. = FALSE)
  .sx_rc(r$rc, what)
  r
}

# the fit itself, from a model frame list as returned by .sx_frame (also used to refit without covariates)
.directcif_core <- function(cl, f, baseline, link, estimation, cause, cond, df, knots, constraint, censoring_grid, init, max_iter, tol,
                            variance = "ipcw", timing = NULL, shape = NULL, mods = NULL) {
  n <- length(f$time); p <- ncol(f$X); K <- max(f$status)
  if (K < 1L) stop("no events", call. = FALSE)
  .dc_per_cause(link, K, "link")
  .dc_per_cause(baseline, K, "baseline")
  if (estimation == "joint" && !is.null(knots) && any(baseline == "spline") &&
      !(is.list(knots) && length(knots) == K && all(vapply(seq_len(K), function(k) { baseline[(k - 1L) %% length(baseline) + 1L] != "spline" || .dc_knots_ok(knots[[k]]) }, NA))))
    stop("knots must be a list with one vector of knots for each cause (", K, " here): two or more log times in increasing order, the boundary knots first and last", call. = FALSE)
  if (estimation == "constrained") .dc_refuse_mods(f, mods, estimation)
  bad <- setdiff(baseline, names(.base_codes))
  if (length(bad)) stop("unknown baseline: ", paste(bad, collapse = ", "), "; choose from ", paste(names(.base_codes), collapse = ", "), call. = FALSE)
  ic <- !is.null(f$time2)
  if (ic && estimation != "joint")
    stop("interval-censored data (Interval()) are fitted with estimation = \"joint\" (the full likelihood); ",
         "the weighted and constrained estimators need exact event times", call. = FALSE)
  if ((!is.null(timing) || !is.null(shape)) && estimation != "constrained")
    stop("timing and shape (covariates of the time distributions G_k) are for estimation = \"constrained\"", call. = FALSE)
  .dc_far_origin(f, if (estimation == "joint" || length(baseline) == 1L) baseline else baseline[as.integer(cause)])
  tk <- if (ic) .ic_mid(f$time, f$time2) else f$time       # times for knots and starting values
  if (estimation == "weighted")
    return(.directcif_weighted(cl, f, as.integer(cause), baseline, link, df, knots, censoring_grid, init, max_iter, tol, variance, mods))
  if (estimation != "joint")
    return(.directcif_single(cl, f, estimation, as.integer(cause), cond, baseline, link, df, knots, censoring_grid, init, max_iter, tol,
                             variance, timing = timing, shape = shape, mods = mods))
  baseline <- rep_len(baseline, K)
  link <- rep_len(as.list(link), K)
  alpha_free <- integer(K); alpha_value <- numeric(K); link_name <- character(K)
  for (k in seq_len(K)) {
    lk <- .parse_link(link[[k]])
    alpha_free[k] <- lk$free; alpha_value[k] <- lk$value; link_name[k] <- lk$name
  }
  code <- unname(.base_codes[baseline])
  kn <- vector("list", K)
  for (k in seq_len(K)) {
    kn[[k]] <- numeric(0)
    if (baseline[k] == "spline") {
      if (!is.null(knots)) kn[[k]] <- as.double(knots[[k]])
      else {
        r <- .C("SX_direct_knots", as.integer(n), as.double(tk), f$status, as.integer(k), as.integer(df),
                knots = double(df + 1L), nk = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
        .sx_rc(r$rc, "directcif (knots)")
        kn[[k]] <- r$knots[seq_len(r$nk)]
      }
    }
  }
  nk <- as.integer(lengths(kn))
  nb <- vapply(seq_len(K), function(k) length(.base_names(baseline[k], nk[k])), integer(1))
  lay <- .dc_vlayout(f, baseline, nb, mods$tvc)
  vn <- if (is.null(lay$V)) character(0) else colnames(lay$V)
  nm <- character(0); index <- NULL; r0 <- 0L
  for (k in seq_len(K)) {
    bn <- .base_names(baseline[k], nk[k])
    zt <- character(0); zr <- character(0)
    if (!is.null(lay$V)) for (j in seq_along(bn)) {
      v <- which(lay$vuse[r0 + j, ] == 1L)
      if (length(v)) { zt <- c(zt, paste0(bn[j], ":", vn[v])); zr <- c(zr, lay$role[v]) }
    }
    r0 <- r0 + length(bn)
    terms_k <- c(bn, if (alpha_free[k]) "alpha", colnames(f$X), zt)
    role_k <- c(rep("baseline", length(bn)), if (alpha_free[k]) "alpha", rep("beta", p), zr)
    nm <- c(nm, paste0(k, ":", terms_k))
    index <- rbind(index, data.frame(cause = k, term = terms_k, role = role_k, stringsAsFactors = FALSE))
  }
  P <- length(nm)
  if (!is.null(init) && length(init) != P) stop("init must have length ", P, call. = FALSE)
  w <- mods$w
  O <- .dc_offset_matrix(f$offset, mods$co$values, n, K)
  clu <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  ncl <- if (is.null(clu)) 0L else max(clu) + 1L
  rob <- isTRUE(mods$robust) || !is.null(clu)
  if (ic) {
    # start: the fit to the midpoints of the intervals (unless init is given)
    if (is.null(init)) {
      r0 <- tryCatch(.dc_fit2(n, p, K, tk, NULL, f$status, f$X, NULL, w, O, lay, alpha_free, alpha_value, code, nk, kn, constraint,
                              NULL, 0L, FALSE, NULL, P, max_iter, tol, "directcif (start of the interval-censored fit)"),
                     error = function(e) NULL)
      if (!is.null(r0) && all(is.finite(r0$theta)) && is.finite(r0$info_d[2L])) init <- r0$theta
    }
    r <- .dc_fit2(n, p, K, f$time, f$time2, f$status, f$X, NULL, w, O, lay, alpha_free, alpha_value, code, nk, kn, constraint,
                  clu, ncl, rob, init, P, max_iter, tol, "directcif (interval-censored)")
  } else {
    r <- .dc_fit2(n, p, K, f$time, NULL, f$status, f$X, f$entry, w, O, lay, alpha_free, alpha_value, code, nk, kn, constraint,
                  clu, ncl, rob, init, P, max_iter, tol, "directcif")
  }
  dg <- list(n_exceed_range = r$diag[1L], max_sum_range = r$diag[2L], n_exceed_inf = r$diag[3L],
             max_sum_inf = r$diag[4L], first_crossing_time = r$diag[5L], grad_maxabs = r$info_d[3L])
  Vm <- matrix(r$var, P, P, dimnames = list(nm, nm))
  Vr <- if (rob) matrix(r$var_robust, P, P, dimnames = list(nm, nm)) else NULL
  co <- mods$co
  DirectCIFFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
               coefficients = stats::setNames(r$theta, nm), vcov = if (rob) Vr else Vm,
               loglik = r$info_d[2L], n = n, nevent = as.integer(sum(f$status > 0L)), iterations = r$info_i[1L],
               converged = as.logical(r$info_i[2L]), flags = r$info_i[3L],
               time = if (ic) ifelse(is.finite(f$time2), f$time2, f$time) else f$time, status = f$status, X = f$X,
               K = as.integer(K), baseline = baseline, link = link_name, base_code = as.integer(code),
               alpha_free = as.integer(alpha_free), alpha_value = as.double(alpha_value), n_knots = nk, knots = kn,
               constraint = isTRUE(constraint), diagnostics = dg, index = index,
               estimation = "joint", interest = NA_integer_, cond = NA_character_, vcov_model = if (rob) Vm else NULL,
               interval = if (ic) list(left = f$time, right = f$time2, type = .ic_type(f$time, f$time2)) else NULL,
               entry = f$entry, weights = w, offset = f$offset, offset_terms = f$offset_terms,
               cause_offset = co$values, cause_offset_formulas = co$formulas, cluster = f$cluster, robust = rob,
               strata = if (is.null(lay$S)) NULL else f$strata, strata_levels = if (is.null(lay$S)) NULL else f$strata_levels,
               strata_vars = if (is.null(lay$S)) NULL else f$strata_vars, tvc = lay$tvc)
}

# Arguments of the weights of the weighted estimator (ADR-028 Q2-Q3): the same arguments, defaults and refusals as fg()
# (censoring groups default to the model strata; a Cox model for the entry time needs delayed entry and a censoring model;
# a censoring model with delayed entry is not combined with censoring groups). Layout only: the weights are built in the core.
.dc_cens_args <- function(f, data, censoring_strata, censoring, truncation, entry_weights) {
  cg <- .fg_cens_groups(censoring_strata, data, f)
  cz <- .fg_cens_covariates(censoring, data, f)
  tz <- .fg_cens_covariates(truncation, data, f, arg = "truncation", what = "covariates of the truncation model")
  if (!is.null(tz) && is.null(f$entry)) stop("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)", call. = FALSE)
  if (!is.null(tz) && is.null(cz))
    stop("truncation = ~ ... needs a censoring model as well (censoring = ~ ...); the Kaplan-Meier weights assume that the entry ",
         "time does not depend on covariates", call. = FALSE)
  if (!is.null(cz) && !is.null(f$entry) && !is.null(cg$codes))
    stop("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet", call. = FALSE)
  list(group = cg$codes, levels = cg$levels, text = cg$text, cz = cz, tz = tz,
       entry_weights = if (is.null(f$entry) || !is.null(cz)) NULL else entry_weights)
}

# the weighted estimator models one cause: robust = TRUE (the variance switch of the joint model) is replaced by `variance`,
# and time-varying effects and cause-specific offsets can be given only for the cause of interest
.dc_check_weighted_args <- function(mods, cause) {
  if (isTRUE(mods$robust))
    stop("robust = TRUE is for estimation = \"joint\" or \"constrained\"; with estimation = \"weighted\" the variance is chosen by ",
         "variance = \"ipcw\" (default), \"robust\" or \"model\", and with cluster() the first two are sums over the clusters",
         call. = FALSE)
  other <- function(v) setdiff(which(!vapply(v, is.null, logical(1))), cause)
  if (!is.null(mods$co$values) && length(o <- other(mods$co$values)))
    stop("cause_offset: with estimation = \"weighted\" only cause ", cause, " is modelled; an offset of cause ",
         paste(o, collapse = ", "), " has no parameter to act on", call. = FALSE)
  if (is.list(mods$tvc) && !inherits(mods$tvc, "formula")) {
    j <- suppressWarnings(as.integer(names(mods$tvc)))
    if (!anyNA(j) && length(o <- setdiff(j, cause)))
      stop("tvc: with estimation = \"weighted\" only cause ", cause, " is modelled; time-varying effects of cause ",
           paste(o, collapse = ", "), " have no parameter to act on", call. = FALSE)
  }
  invisible(NULL)
}

# tvc of the weighted fit of `cause`: a formula (every cause) or the element of the list named by the cause; NULL if none
.dc_tvc_weighted <- function(tvc, cause, baseline) {
  if (is.null(tvc)) return(NULL)
  if (!inherits(tvc, "formula")) {
    if (!is.list(tvc) || is.null(names(tvc)) || any(!nzchar(names(tvc))))
      stop("tvc must be a one-sided formula such as ~ x, or a list of them named by the causes, such as list(\"1\" = ~ x)",
           call. = FALSE)
    j <- suppressWarnings(as.integer(names(tvc)))
    if (anyNA(j) || any(as.character(j) != names(tvc))) stop("tvc: the names must be causes of the data", call. = FALSE)
    if (anyDuplicated(j)) stop("tvc: a cause is named twice", call. = FALSE)
    if (!cause %in% j) return(NULL)
    tvc <- tvc[[match(cause, j)]]
  }
  if (baseline != "spline")
    stop("tvc: time-varying effects need baseline = \"spline\" (cause ", cause, " has baseline \"", baseline, "\"); ",
         "they are the interaction of a covariate with the spline of log time", call. = FALSE)
  tvc
}

# estimation = "weighted": the cause of interest alone by the weighted likelihood of its subdistribution on weighted
# counting-process rows (Fine & Gray 1999 sec. 3; ADR-028), with delayed entry, case weights, clusters, strata, offsets,
# time-varying effects, censoring groups and Cox models for the censoring and entry times, through sc_directcif_fit2
.directcif_weighted <- function(cl, f, cause, baseline, link, df, knots, grid, init, max_iter, tol, variance, mods) {
  n <- length(f$time); p <- ncol(f$X)
  if (length(cause) != 1L || is.na(cause) || !any(f$status == cause)) stop("no events of cause ", cause, call. = FALSE)
  pick <- function(v) if (length(v) >= cause && length(v) > 1L) v[[cause]] else v[[1L]]
  baseline <- pick(baseline)
  lk <- .parse_link(pick(as.list(link)))
  code <- unname(.base_codes[[baseline]])
  kn <- numeric(0)
  if (baseline == "spline") {
    if (!is.null(knots)) {
      kn <- if (is.list(knots) && length(knots)) pick(knots) else knots
      if (!.dc_knots_ok(kn)) stop("knots must be two or more log times in increasing order, the boundary knots first and last", call. = FALSE)
      kn <- as.double(kn)
    }
    else {
      r <- .C("SX_direct_knots", as.integer(n), f$time, f$status, cause, as.integer(df),
              knots = double(df + 1L), nk = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      .sx_rc(r$rc, "directcif (knots)")
      kn <- r$knots[seq_len(r$nk)]
    }
  }
  nk <- length(kn)
  bn <- .base_names(baseline, nk)
  lay <- .dc_vlayout(f, baseline, length(bn), .dc_tvc_weighted(mods$tvc, cause, baseline))
  if (!is.null(lay$tvc)) lay$tvc$spec <- mods$tvc
  vn <- if (is.null(lay$V)) character(0) else colnames(lay$V)
  zt <- character(0); zr <- character(0)
  if (!is.null(lay$V)) for (j in seq_along(bn)) {
    v <- which(lay$vuse[j, ] == 1L)
    if (length(v)) { zt <- c(zt, paste0(bn[j], ":", vn[v])); zr <- c(zr, lay$role[v]) }
  }
  terms1 <- c(bn, if (lk$free) "alpha", colnames(f$X), zt)
  role1 <- c(rep("baseline", length(bn)), if (lk$free) "alpha", rep("beta", p), zr)
  nm <- paste0(cause, ":", terms1)
  index <- data.frame(cause = cause, term = terms1, role = role1, stringsAsFactors = FALSE)
  P <- length(nm)
  if (!is.null(init) && length(init) != P) stop("init must have length ", P, call. = FALSE)
  co <- mods$co
  ov <- .off_total(f$offset, if (is.null(co$values)) NULL else co$values[[cause]])
  O <- if (is.null(ov)) NULL else matrix(as.double(ov), n, 1L)
  clu <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  ncl <- if (is.null(clu)) 0L else max(clu) + 1L
  cens <- mods$cens
  wt <- list(interest = cause, group = cens$group, cz = cens$cz$X, tz = cens$tz$X,
             geskus = identical(cens$entry_weights, "geskus"), grid = as.integer(grid))
  r <- .dc_fit2(n, p, 1L, f$time, NULL, f$status, f$X, f$entry, mods$w, O, lay, lk$free, lk$value, code, nk, list(kn), FALSE,
                clu, ncl, TRUE, init, P, max_iter, tol, "directcif (weighted)", wt)
  mk <- function(v) matrix(v, P, P, dimnames = list(nm, nm))
  vm <- mk(r$var); vrob <- mk(r$var_robust); vip <- mk(r$var_analytic)
  if (variance == "ipcw" && !all(is.finite(vip))) {
    warning("the variance with the censoring term could not be computed; the robust variance is used", call. = FALSE)
    variance <- "robust"
  }
  # one modelled cause: its incidence cannot exceed 1, so the diagnostics of the sum of the incidences are not computed
  dg <- list(n_exceed_range = 0, max_sum_range = NA_real_, n_exceed_inf = 0, max_sum_inf = NA_real_,
             first_crossing_time = NA_real_, grad_maxabs = r$info_d[3L],
             variance = variance, vcov_robust = vrob, vcov_ipcw = vip)
  pc <- if (is.null(wt$cz)) 0L else ncol(wt$cz); pt <- if (is.null(wt$tz)) 0L else ncol(wt$tz)
  cn <- if (pc) colnames(wt$cz); tn <- if (pt) colnames(wt$tz)
  DirectCIFFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
               coefficients = stats::setNames(r$theta, nm), vcov = switch(variance, ipcw = vip, robust = vrob, model = vm),
               loglik = r$info_d[2L], n = n, nevent = as.integer(sum(f$status == cause)), iterations = r$info_i[1L],
               converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], time = f$time, status = f$status, X = f$X,
               K = as.integer(max(f$status)), baseline = baseline, link = lk$name, base_code = as.integer(code),
               alpha_free = as.integer(lk$free), alpha_value = as.double(lk$value), n_knots = as.integer(nk), knots = list(kn),
               constraint = FALSE, diagnostics = dg, index = index,
               estimation = "weighted", interest = cause, cond = NA_character_, vcov_model = vm,
               entry = f$entry, weights = mods$w, offset = f$offset, offset_terms = f$offset_terms,
               cause_offset = co$values, cause_offset_formulas = co$formulas, cluster = f$cluster, robust = FALSE,
               strata = if (is.null(lay$S)) NULL else f$strata, strata_levels = if (is.null(lay$S)) NULL else f$strata_levels,
               strata_vars = if (is.null(lay$S)) NULL else f$strata_vars, tvc = lay$tvc,
               cens_group = cens$group, cens_levels = if (is.null(cens$group)) NULL else cens$levels, cens_text = cens$text,
               cens_z = wt$cz, cens_formula = cens$cz$text, trunc_z = wt$tz, trunc_formula = cens$tz$text,
               entry_weights = cens$entry_weights,
               cens_coefficients = if (pc) stats::setNames(r$cens_beta, cn),
               cens_vcov = if (pc) matrix(r$cens_var, pc, pc, dimnames = list(cn, cn)),
               trunc_coefficients = if (pt) stats::setNames(r$trunc_beta, tn),
               trunc_vcov = if (pt) matrix(r$trunc_var, pt, pt, dimnames = list(tn, tn)))
}

# estimation = "constrained": one directly modelled cause and the time distributions of the others
.directcif_single <- function(cl, f, estimation, cause, cond, baseline, link, df, knots, grid, init, max_iter, tol,
                              variance = "ipcw", timing = NULL, shape = NULL, mods = NULL) {
  n <- length(f$time); p <- ncol(f$X); K <- max(f$status)
  if (length(cause) != 1L || is.na(cause) || !any(f$status == cause)) stop("no events of cause ", cause, call. = FALSE)
  pick <- function(v) if (length(v) >= cause && length(v) > 1L) v[[cause]] else v[[1L]]
  baseline <- pick(baseline)
  lk <- .parse_link(pick(as.list(link)))
  code <- unname(.base_codes[[baseline]])
  kn <- numeric(0)
  bn <- NULL
  has_cc <- FALSE
  if (estimation == "constrained") {
    if (K < 2L) stop("estimation = \"constrained\" needs at least two causes", call. = FALSE)
    miss <- setdiff(seq_len(K), unique(f$status[f$status > 0L]))
    if (length(miss)) stop("estimation = \"constrained\": no events of cause ", paste(miss, collapse = ", "), call. = FALSE)
    if (length(cond) != 1L && length(cond) != K - 1L)
      stop("cond must be one name for all competing causes or one per competing cause (", K - 1L, " here), not ", length(cond), " names", call. = FALSE)
    cond <- rep_len(cond, K - 1L)
    if (baseline %in% c("weibull", "spline")) stop("estimation = \"constrained\" needs a baseline with a plateau (not weibull or spline)", call. = FALSE)
  }
  nk <- length(kn)
  bn <- .base_names(baseline, nk)
  terms1 <- c(bn, if (lk$free) "alpha", colnames(f$X))
  role1 <- c(rep("baseline", length(bn)), if (lk$free) "alpha", rep("beta", p))
  nm <- paste0(cause, ":", terms1)
  index <- data.frame(cause = cause, term = terms1, role = role1, stringsAsFactors = FALSE)
  if (estimation == "constrained") {
    other <- setdiff(seq_len(K), cause)                 # competing causes; the first is the reference of the shares
    for (j in seq_along(other)) {
      gn <- .cond_names(cond[j])
      nm <- c(nm, paste0(other[j], ":", gn))
      index <- rbind(index, data.frame(cause = other[j], term = gn, role = "conditional", stringsAsFactors = FALSE))
    }
    if (K > 2L) for (j in seq_along(other)[-1L]) {
      sn <- c("share_(Intercept)", if (p) paste0("share_", colnames(f$X)))
      nm <- c(nm, paste0(other[j], ":", sn))
      index <- rbind(index, data.frame(cause = other[j], term = sn, role = c("share", rep("share_beta", p)), stringsAsFactors = FALSE))
    }
    # covariates of the G_k: time ratios of every competing cause, then shape effects (as in the C++ core)
    wuse <- .cond_use(timing, f, other, "timing")
    vuse <- .cond_use(shape, f, other, "shape")
    for (part in list(list(u = wuse, pre = "time_", role = "timing"), list(u = vuse, pre = "shape_", role = "shape")))
      for (j in seq_along(other)) {
        cols <- which(part$u[j, ] == 1L)
        if (!length(cols)) next
        tn <- paste0(part$pre, colnames(f$X)[cols])
        nm <- c(nm, paste0(other[j], ":", tn))
        index <- rbind(index, data.frame(cause = other[j], term = tn, role = part$role, stringsAsFactors = FALSE))
      }
    has_cc <- any(wuse == 1L) || any(vuse == 1L)
    if (has_cc) {
      for (j in seq_along(other)) {
        npj <- 2L + sum(wuse[j, ]) + sum(vuse[j, ])
        nej <- sum(f$status == other[j])
        if (npj > 2L && nej < 10L * npj)
          warning("cause ", other[j], ": ", nej, " events for the ", npj, " parameters of its time distribution; ",
                  "the time ratios and shape effects may be poorly estimated", call. = FALSE)
      }
    }
  }
  P <- length(nm)
  if (!is.null(init) && length(init) != P) stop("init must have length ", P, call. = FALSE)
  ini <- if (is.null(init)) double(P) else as.double(init)
  vm <- NULL
  # delayed entry, case weights, clusters (ADR-029): one call of sc_constrainedK_fit2; without them the earlier entry points,
  # whose results are unchanged
  clu <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  rob <- isTRUE(mods$robust) || !is.null(clu)
  w <- mods$w
  if (!is.null(f$entry) || !is.null(w) || rob) {
    if (!has_cc) { wuse <- matrix(0L, K - 1L, p); vuse <- wuse }
    stk <- ifelse(f$status == 0L, 0L, ifelse(f$status == cause, 1L, match(f$status, other) + 1L))
    r <- .C("SX_constrainedK_fit2", as.integer(n), as.integer(p), as.integer(!is.null(f$entry)),
            if (is.null(f$entry)) double(1) else as.double(f$entry), f$time, as.integer(stk), .rm(f$X), as.integer(K),
            as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
            as.integer(lk$free), as.double(lk$value), as.integer(code), as.integer(unname(.cond_codes[cond])),
            if (p) as.integer(t(wuse)) else integer(1), if (p) as.integer(t(vuse)) else integer(1),
            as.integer(!is.null(clu)), if (is.null(clu)) integer(1) else clu, as.integer(if (is.null(clu)) 0L else max(clu) + 1L),
            as.integer(!is.null(init)), ini, as.integer(max_iter), as.double(tol), as.integer(rob),
            theta = double(P), var = double(P * P), var_robust = double(if (rob) P * P else 1L),
            info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "directcif (constrained)")
    nev <- as.integer(sum(f$status > 0L))
    if (rob) {
      vm <- matrix(r$var, P, P, dimnames = list(nm, nm))
      r$var <- r$var_robust
    }
  } else if (has_cc) {
    stk <- ifelse(f$status == 0L, 0L, ifelse(f$status == cause, 1L, match(f$status, other) + 1L))
    r <- .C("SX_constrainedK_fit_cov", as.integer(n), as.integer(p), f$time, as.integer(stk), .rm(f$X), as.integer(K),
            as.integer(lk$free), as.double(lk$value), as.integer(code), as.integer(unname(.cond_codes[cond])),
            as.integer(t(wuse)), as.integer(t(vuse)),
            as.integer(!is.null(init)), ini, as.integer(max_iter), as.double(tol),
            theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "directcif (constrained, covariates of G)")
    nev <- as.integer(sum(f$status > 0L))
  } else if (K > 2L) {
    stk <- ifelse(f$status == 0L, 0L, ifelse(f$status == cause, 1L, match(f$status, other) + 1L))
    r <- .C("SX_constrainedK_fit", as.integer(n), as.integer(p), f$time, as.integer(stk), .rm(f$X), as.integer(K),
            as.integer(lk$free), as.double(lk$value), as.integer(code), as.integer(unname(.cond_codes[cond])),
            as.integer(!is.null(init)), ini, as.integer(max_iter), as.double(tol),
            theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "directcif (constrained)")
    nev <- as.integer(sum(f$status > 0L))
  } else {
    st12 <- ifelse(f$status == 0L, 0L, ifelse(f$status == cause, 1L, 2L))
    r <- .C("SX_constrained_fit", as.integer(n), as.integer(p), f$time, as.integer(st12), .rm(f$X),
            as.integer(lk$free), as.double(lk$value), as.integer(code), as.integer(.cond_codes[[cond]]),
            as.integer(!is.null(init)), ini, as.integer(max_iter), as.double(tol),
            theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "directcif (constrained)")
    nev <- as.integer(sum(f$status > 0L))
  }
  dg <- list(n_exceed_range = 0, max_sum_range = NA_real_, n_exceed_inf = 0, max_sum_inf = NA_real_,
             first_crossing_time = NA_real_, grad_maxabs = r$info_d[3L])
  DirectCIFFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
               coefficients = stats::setNames(r$theta, nm), vcov = matrix(r$var, P, P, dimnames = list(nm, nm)),
               loglik = r$info_d[2L], n = n, nevent = nev, iterations = r$info_i[1L],
               converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], time = f$time, status = f$status, X = f$X,
               K = as.integer(K), baseline = baseline, link = lk$name, base_code = as.integer(code),
               alpha_free = as.integer(lk$free), alpha_value = as.double(lk$value), n_knots = as.integer(nk), knots = list(kn),
               constraint = FALSE, diagnostics = dg, index = index,
               estimation = estimation, interest = cause, cond = if (estimation == "constrained") cond else NA_character_,
               vcov_model = vm,
               cond_cov = if (has_cc) list(wuse = wuse, vuse = vuse) else NULL,
               entry = f$entry, weights = w, cluster = f$cluster, robust = rob)
}

# Covariates of the time distributions G_k of the constrained model (arguments timing and shape):
# a one-sided formula for every competing cause, or a list of them named by the competing causes.
# Their terms must be terms of the model formula, so that covariate profiles, newdata and averages
# over the sample are defined once for the whole model. Returns the (K - 1) x p flags of the
# columns of the design matrix, rows in the order of the competing causes.
.cond_use <- function(spec, f, other, what) {
  p <- ncol(f$X)
  use <- matrix(0L, length(other), p, dimnames = list(as.character(other), colnames(f$X)))
  if (is.null(spec)) return(use)
  if (p == 0L) stop(what, " needs covariates in the model formula", call. = FALSE)
  if (inherits(spec, "formula")) {
    use[, .cond_columns(spec, f, what)] <- 1L
    return(use)
  }
  if (!is.list(spec) || is.null(names(spec)) || any(!nzchar(names(spec))))
    stop(what, " must be a one-sided formula such as ~ age, or a list of them named by the competing causes, ",
         "such as list(\"2\" = ~ age, \"3\" = ~ age + sex)", call. = FALSE)
  j <- match(names(spec), as.character(other))
  if (anyNA(j))
    stop(what, ": ", paste(names(spec)[is.na(j)], collapse = ", "), " is not a competing cause (the competing causes are ",
         paste(other, collapse = ", "), ")", call. = FALSE)
  if (anyDuplicated(j)) stop(what, ": a competing cause is named twice", call. = FALSE)
  for (i in seq_along(spec)) use[j[i], .cond_columns(spec[[i]], f, what)] <- 1L
  use
}

# columns of the design matrix of the terms of a one-sided formula; every term must be a term of
# the model formula (interactions match in any order of their variables)
.cond_columns <- function(fml, f, what) {
  if (!inherits(fml, "formula") || length(fml) != 2L)
    stop(what, " must be a one-sided formula such as ~ age (or a list of them)", call. = FALSE)
  lab <- attr(stats::terms(fml), "term.labels")
  if (!length(lab)) return(integer(0))
  norm <- function(x) vapply(strsplit(gsub(" ", "", x, fixed = TRUE), ":", fixed = TRUE),
                             function(v) paste(sort(v), collapse = ":"), character(1))
  m <- match(norm(lab), norm(attr(f$terms, "term.labels")))
  if (anyNA(m))
    stop(what, ": ", paste(lab[is.na(m)], collapse = ", "), " must also be a term of the model formula", call. = FALSE)
  which(attr(f$X, "assign") %in% m)
}

# the covariates of the G_k of a fit (NULL without them, also for fits made by older versions)
.cc_of <- function(fit) tryCatch(fit@cond_cov, error = function(e) NULL)

# predictions of the constrained model with K >= 3 causes or with covariates of the G_k:
# average = 1 gives the mean over the rows of Xn
.ck_predict <- function(f, kk, Xn, times, usevar, v, average) {
  nn <- nrow(Xn); nt <- length(times); p <- ncol(Xn); m <- if (average) 1L else nn
  cc <- .cc_of(f)
  if (is.null(cc))
    .C("SX_constrainedK_predict", as.integer(p), f@K, f@alpha_free, as.double(f@alpha_value), f@base_code,
       as.integer(unname(.cond_codes[f@cond])), as.double(f@coefficients), as.integer(usevar), v,
       as.integer(kk), as.integer(average), as.integer(nn), .rm(Xn), as.integer(nt), as.double(times),
       cif = double(m * nt), se = double(m * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  else
    .C("SX_constrainedK_predict_cov", as.integer(p), f@K, f@alpha_free, as.double(f@alpha_value), f@base_code,
       as.integer(unname(.cond_codes[f@cond])), as.integer(t(cc$wuse)), as.integer(t(cc$vuse)),
       as.double(f@coefficients), as.integer(usevar), v,
       as.integer(kk), as.integer(average), as.integer(nn), .rm(Xn), as.integer(nt), as.double(times),
       cif = double(m * nt), se = double(m * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
}

# index of a cause in the constrained model: 1 = cause of interest, 2..K = the others in order
.constrained_index <- function(object, cause) {
  if (cause == object@interest) 1L else match(cause, setdiff(seq_len(object@K), object@interest)) + 1L
}

# does a direct fit need more than the covariate columns for a prediction (strata, time-varying effects, offsets)
.dc_has_design <- function(object) {
  g <- function(nm) tryCatch(S7::prop(object, nm), error = function(e) NULL)
  !is.null(g("strata")) || !is.null(g("tvc")) || !is.null(g("offset")) || !is.null(g("cause_offset"))
}

# V of a joint fit for the rows of a design: the time-varying columns of X, then the stratum indicators
.dc_V <- function(object, X, codes) {
  tv <- object@tvc
  Tm <- if (is.null(tv)) NULL else X[, tv$cols, drop = FALSE]
  S <- if (is.null(object@strata)) NULL else .par_strata_cols(codes, object@strata_levels, object@strata_vars)
  cbind(Tm, S)
}

# the whole design of a direct fit for new data (NULL: the rows of the fit): X, the n x K offset matrix (NULL: none), V
.dc_design <- function(object, newdata = NULL) {
  X <- .sx_some_rows(.sx_newX(object, newdata))
  if (!.dc_has_design(object)) return(list(X = X, offset = NULL, V = NULL))
  O <- NULL
  if (.csc_has_offset(object)) {
    sh <- .sx_newoffset(object, newdata)
    cv <- lapply(seq_len(object@K), function(k) .csc_cause_only(object, k, newdata))
    O <- .dc_offset_matrix(sh, if (all(vapply(cv, is.null, logical(1)))) NULL else cv, nrow(X), object@K)
    if (object@estimation == "weighted") O <- O[, object@interest, drop = FALSE]     # the cause of interest only
  }
  list(X = X, offset = O, V = .dc_V(object, X, .sx_newstrata(object, newdata)))
}

# typical design for curves and printed risks without newdata: typical covariate values (.profile), one row per stratum,
# offsets at their sample mean
.dc_profile <- function(object) {
  pf <- .profile(object)
  if (!.dc_has_design(object)) return(list(X = pf$X, offset = NULL, V = NULL, labels = "typical covariate values", desc = pf$label))
  L <- if (is.null(object@strata)) 1L else length(object@strata_levels)
  X <- pf$X[rep(1L, L), , drop = FALSE]
  O <- NULL
  if (.csc_has_offset(object)) {
    O0 <- .dc_design(object, NULL)$offset
    O <- matrix(.sx_colmeans(O0), L, ncol(O0), byrow = TRUE)
  }
  lab <- paste0("typical covariate values", if (L > 1L) paste0(", stratum ", object@strata_levels) else "",
                if (!is.null(O)) ", offset at its mean" else "")
  list(X = X, offset = O, V = .dc_V(object, X, seq_len(L) - 1L), labels = lab,
       desc = paste0(pf$label, if (!is.null(O)) "; offset at its sample mean" else ""))
}

# rows i of a design
.dc_rows <- function(D, i) {
  list(X = D$X[i, , drop = FALSE], offset = if (is.null(D$offset)) NULL else D$offset[i, , drop = FALSE],
       V = if (is.null(D$V)) NULL else D$V[i, , drop = FALSE])
}

# flags of the columns V of a joint fit, rebuilt from its parameter index (rows cause by cause, baseline parameter by
# parameter, as in .dc_vlayout)
.dc_vuse <- function(object, D) {
  if (is.null(D$V)) return(NULL)
  vn <- colnames(D$V); ix <- object@index
  rows <- list()
  for (k in seq_len(object@K)) {
    bn <- ix$term[ix$cause == k & ix$role == "baseline"]
    zt <- ix$term[ix$cause == k & ix$role %in% c("strata", "tvc")]
    for (b in bn) rows[[length(rows) + 1L]] <- as.integer(paste0(b, ":", vn) %in% zt)
  }
  do.call(rbind, rows)
}

# predictions of the joint and weighted models through sc_directcif_predict2: Kc causes in the fit (1 for weighted), kk the
# cause in the fit; average = 1 gives the mean over the rows
.dc_predict2 <- function(object, Kc, kk, D, times, usevar, v, average) {
  nn <- nrow(D$X); nt <- length(times); p <- ncol(object@X); m <- if (average) 1L else nn
  nv <- if (is.null(D$V)) 0L else ncol(D$V)
  vuse <- if (nv) .dc_vuse(object, D) else NULL
  .C("SX_direct_predict2", as.integer(p), as.integer(Kc), object@alpha_free, as.double(object@alpha_value), object@base_code,
     object@n_knots, as.double(unlist(object@knots)), as.integer(nv), if (nv) as.integer(t(vuse)) else integer(1),
     as.double(object@coefficients), as.integer(usevar), v, as.integer(kk), as.integer(nn), .rm(D$X),
     as.integer(!is.null(D$offset)), if (is.null(D$offset)) double(1) else .rm(D$offset), if (nv) .rm(D$V) else double(1),
     as.integer(nt), as.double(times), as.integer(average),
     cif = double(m * nt), se = double(m * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
}

# the cause of a prediction: one number; by default the first cause, or the cause of interest
.dc_one_cause <- function(object, cause) {
  if (is.null(cause)) return(if (object@estimation == "joint") 1L else object@interest)
  if (length(cause) != 1L) stop("cause must be the number of one cause; call predict() once for each cause", call. = FALSE)
  as.integer(cause)
}

# D: the design of the rows (.dc_design); a matrix of covariates alone is accepted for fits without strata, time-varying
# effects or offsets
.direct_predict <- function(object, D, times, cause, se) {
  if (!is.list(D)) {
    if (.dc_has_design(object)) stop("internal: the prediction of this direct model needs its whole design", call. = FALSE)
    D <- list(X = D, offset = NULL, V = NULL)
  }
  Xn <- D$X
  nn <- nrow(Xn); nt <- length(times); p <- ncol(object@X)
  cause <- .dc_one_cause(object, cause)
  usevar <- isTRUE(se) && all(is.finite(object@vcov))
  v <- if (usevar) as.double(object@vcov) else double(1)
  if (object@estimation == "joint") {
    if (cause < 1L || cause > object@K) stop("cause must be between 1 and ", object@K, call. = FALSE)
    r <- .dc_predict2(object, object@K, cause, D, times, usevar, v, 0L)
  } else if (object@estimation == "weighted") {
    if (cause != object@interest) stop("this model was fitted for cause ", object@interest, " only", call. = FALSE)
    r <- .dc_predict2(object, 1L, 1L, D, times, usevar, v, 0L)
  } else {
    if (!cause %in% seq_len(object@K)) stop("cause must be between 1 and ", object@K, call. = FALSE)
    kk <- .constrained_index(object, cause)
    if (object@K > 2L || !is.null(.cc_of(object)))
      r <- .ck_predict(object, kk, Xn, times, usevar, v, 0L)
    else
      r <- .C("SX_constrained_predict", as.integer(p), object@alpha_free, as.double(object@alpha_value), object@base_code,
              as.integer(.cond_codes[[object@cond]]), as.double(object@coefficients), as.integer(usevar), v,
              kk, as.integer(nn), .rm(Xn), as.integer(nt), as.double(times),
              cif = double(nn * nt), se = double(nn * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  }
  .sx_rc(r$rc, "directcif prediction")
  dn <- list(NULL, paste0("t=", times))
  cif <- .matrix_rm(r$cif, nn, nt, dn)
  if (!isTRUE(se)) return(cif)
  list(cif = cif, se = if (usevar) .matrix_rm(r$se, nn, nt, dn) else matrix(NA_real_, nn, nt, dimnames = dn))
}

S7::method(predict, DirectCIFFit) <- function(object, newdata = NULL, times, cause = NULL, se = FALSE, type = c("cif", "rmtl"), ...) {
  .sx_check_args()
  if (missing(times) && !identical(type, "rmtl")) stop("predict(): times are needed: the cumulative incidence is predicted at given times", call. = FALSE)
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "directcif()", NULL)
  type <- match.arg(type)
  if (type == "rmtl") return(.direct_rmtl(object, .dc_design(object, newdata), times, cause, se))
  .direct_predict(object, .dc_design(object, newdata), times, cause, se)
}

# predict() of fits that give cumulative incidences without a `type` argument: type = "rmtl" would otherwise be ignored
# through `...` and incidences returned in its place (project rule 13)
.refuse_rmtl_type <- function(dots, what) {
  if (identical(dots$type, "rmtl"))
    stop("type = \"rmtl\" is not available for ", what, " fits: predict() gives cumulative incidences. The restricted ",
         "mean time lost is given by predict(type = \"rmtl\") of a directcif() fit, or non-parametrically by rmtl()",
         call. = FALSE)
  invisible(NULL)
}

# model-based restricted mean time lost of a cause at the horizons `times` (the integral of the fitted CIF from 0, with
# delta-method standard errors; sc_directcif_rmtl2, sc_constrainedK_rmtl_cov, sc_constrained_rmtl); D as in .direct_predict
.direct_rmtl <- function(object, D, times, cause, se) {
  if (missing(times) || !length(times)) stop("times (the horizons tau) must be given for type = \"rmtl\"", call. = FALSE)
  if (!is.numeric(times) || any(!is.finite(times)) || any(times < 0))
    stop("times (the horizons tau) must be finite and non-negative for type = \"rmtl\"", call. = FALSE)
  if (!is.list(D)) {
    if (.dc_has_design(object)) stop("internal: the prediction of this direct model needs its whole design", call. = FALSE)
    D <- list(X = D, offset = NULL, V = NULL)
  }
  Xn <- D$X; nn <- nrow(Xn); nt <- length(times); p <- ncol(object@X)
  cause <- .dc_one_cause(object, cause)
  usevar <- isTRUE(se) && all(is.finite(object@vcov))
  v <- if (usevar) as.double(object@vcov) else double(1)
  if (object@estimation %in% c("joint", "weighted")) {
    if (object@estimation == "joint") {
      if (cause < 1L || cause > object@K) stop("cause must be between 1 and ", object@K, call. = FALSE)
      Kc <- object@K; kk <- cause
    } else {
      if (cause != object@interest) stop("this model was fitted for cause ", object@interest, " only", call. = FALSE)
      Kc <- 1L; kk <- 1L
    }
    nv <- if (is.null(D$V)) 0L else ncol(D$V)
    vuse <- if (nv) .dc_vuse(object, D) else NULL
    r <- .C("SX_direct_rmtl2", as.integer(p), as.integer(Kc), object@alpha_free, as.double(object@alpha_value), object@base_code,
            object@n_knots, as.double(unlist(object@knots)), as.integer(nv), if (nv) as.integer(t(vuse)) else integer(1),
            as.double(object@coefficients), as.integer(usevar), v, as.integer(kk), as.integer(nn), .rm(Xn),
            as.integer(!is.null(D$offset)), if (is.null(D$offset)) double(1) else .rm(D$offset), if (nv) .rm(D$V) else double(1),
            as.integer(nt), as.double(times), 0L,
            out = double(nn * nt), se = double(nn * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  } else {
    if (!cause %in% seq_len(object@K)) stop("cause must be between 1 and ", object@K, call. = FALSE)
    kk <- .constrained_index(object, cause)
    cc <- .cc_of(object)
    if (object@K > 2L || !is.null(cc))
      r <- .C("SX_constrainedK_rmtl", as.integer(p), object@K, object@alpha_free, as.double(object@alpha_value), object@base_code,
              as.integer(unname(.cond_codes[object@cond])), as.integer(!is.null(cc)),
              if (is.null(cc)) integer(1) else as.integer(t(cc$wuse)), if (is.null(cc)) integer(1) else as.integer(t(cc$vuse)),
              as.double(object@coefficients), as.integer(usevar), v, as.integer(kk), 0L, as.integer(nn), .rm(Xn),
              as.integer(nt), as.double(times),
              out = double(nn * nt), se = double(nn * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    else
      r <- .C("SX_constrained_rmtl", as.integer(p), object@alpha_free, as.double(object@alpha_value), object@base_code,
              as.integer(.cond_codes[[object@cond]]), as.double(object@coefficients), as.integer(usevar), v,
              kk, 0L, as.integer(nn), .rm(Xn), as.integer(nt), as.double(times),
              out = double(nn * nt), se = double(nn * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  }
  .sx_rc(r$rc, "directcif restricted mean time lost")
  dn <- list(NULL, paste0("tau=", times))
  out <- .matrix_rm(r$out, nn, nt, dn)
  if (!isTRUE(se)) return(out)
  list(rmtl = out, se = if (usevar) .matrix_rm(r$se, nn, nt, dn) else matrix(NA_real_, nn, nt, dimnames = dn))
}
