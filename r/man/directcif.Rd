\name{directcif}
\alias{directcif}
\title{Direct parametric regression for cumulative incidence functions}
\usage{
directcif(
  formula,
  data,
  baseline = "gompertz",
  link = "PH",
  estimation = c("joint", "weighted", "constrained"),
  cause = 1L,
  cond = c("weibull", "logistic", "loglogistic", "lognormal"),
  timing = NULL,
  shape = NULL,
  df = 3L,
  knots = NULL,
  constraint = FALSE,
  censoring_grid = 0L,
  variance = c("ipcw", "robust", "model"),
  weights = NULL,
  robust = FALSE,
  cause_offset = NULL,
  tvc = NULL,
  censoring_strata = NULL,
  entry_weights = c("zhang", "geskus"),
  censoring = NULL,
  truncation = NULL,
  init = NULL,
  max_iter = 500L,
  tol = 1e-10,
  threads = 2L
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates} (or \code{~ 1}); status 0 = censored,
1, 2, ..., K = cause. \code{Event(time, status, entry = entry)} gives delayed entry (left truncation),
and the formula may contain \code{strata()}, \code{cluster()} and \code{offset()}; these, like
\code{weights}, \code{cause_offset} and \code{tvc}, are available with
\code{estimation = "joint"} and \code{"weighted"}; \code{"constrained"} takes delayed entry, \code{weights}
and \code{cluster()} (see the section Delayed entry, weights, clusters, strata, offsets and
time-varying effects). For interval-censored times,
\code{Interval(left, right, cause = cause) ~ covariates} (see the section Interval-censored
data).}

\item{data}{a data frame. Rows with missing values are removed.}

\item{baseline}{the baseline family, one for all causes or one per cause (see Details):
\code{"gompertz"} (default), \code{"gompertz3"}, \code{"weibull"}, \code{"mix_weibull"},
\code{"mix_loglogistic"}, \code{"mix_lognormal"}, \code{"logistic3"} or \code{"spline"}.
Families with a plateau (Gompertz with \eqn{\rho < 0}, the mixtures, \code{"logistic3"}) estimate
the long-term incidence \eqn{F_k(\infty)}; \code{"weibull"} and \code{"spline"} go to 1.}

\item{link}{\code{"PH"} (\eqn{\alpha = 0}, default), \code{"PO"} (\eqn{\alpha = 1}), \code{"GOR"}
(\eqn{\alpha} estimated), or a number, 0 or larger, giving a fixed \eqn{\alpha}; one value for all causes or one per
cause (any other number of values is refused).}

\item{estimation}{\code{"joint"} (default): all causes by the full likelihood. \code{"weighted"}:
the cause of interest alone, with censoring weights as in Fine and Gray, so that no model for
the other causes is needed. \code{"constrained"}: all causes, with incidences that add up to one
at infinity for every covariate value (Shi, Cheng and Jeong 2013 for two causes; extended here to
any number of causes). See Details.}

\item{cause}{the cause of interest for \code{"weighted"} and \code{"constrained"}.}

\item{cond}{\code{"constrained"} only: the distribution \eqn{G_k} of the time to a competing
event given that it occurs: \code{"weibull"} (default), \code{"logistic"}
(modified logistic, as in Shi et al.), \code{"loglogistic"} or \code{"lognormal"}. The Weibull distribution contains the
exponential distribution; with \code{"logistic"} a timing close to exponential has no maximum of the likelihood (see
Messages and common problems). \code{"logistic"} was the default up to version 1.0.2. One value for all competing
causes, or one per competing cause (in the order of the cause codes, the cause of interest left
out).}

\item{timing}{\code{"constrained"} only: covariates of the time to a competing event, through an
accelerated failure time model for \eqn{G_k} (see the section Covariates of the time
distributions). A one-sided formula such as \code{~ age} for every competing cause, or a list
of them named by the competing causes, such as \code{list("2" = ~ age, "3" = ~ age + sex)}.
Its terms must also be terms of the model formula. \code{NULL} (default): \eqn{G_k} has no
covariates, the model of Shi, Cheng and Jeong (2013).}

\item{shape}{\code{"constrained"} only: covariates of the shape of \eqn{G_k} (the same forms as
\code{timing}). With \code{timing}, the time ratio then changes with time.}

\item{df}{degrees of freedom of the spline baseline.}

\item{knots}{optional list with one vector for each cause: the knots (log time, increasing, boundary knots first and last),
for the spline baseline; a list of another length or a vector is refused. With \code{"weighted"} also one vector, the knots of the
cause of interest.}

\item{constraint}{\code{"joint"} only: keep the sum of the fitted incidences below 1 within
follow-up (see Details). \code{TRUE} with another \code{estimation} is refused.}

\item{censoring_grid}{\code{"weighted"} only: coarsen the estimated censoring distribution to at
most this many support points (0 = exact). With the PH link the exact fit and its variance need a time linear in the
sample size, and so with the other links (about 0.1 s at \eqn{n = 16000}), unless the baseline is a spline or the
censoring distribution comes from a model: there the cost grows with the number of competing events times the
number of support points (seconds at \eqn{n = 10000}), and a grid can shorten it. With delayed
entry, censoring groups or a censoring model the grid coarsens the cut points of the weights of every
group in the same way; the variance \code{"ipcw"} is always computed on the exact weights.}

\item{variance}{\code{"weighted"} only: the standard errors. \code{"ipcw"} (default): sandwich
variance that includes the effect of estimating the censoring distribution (see Details).
\code{"robust"}: sandwich variance with the censoring distribution treated as known.
\code{"model"}: inverse information of the weighted pseudo-likelihood. All three matrices are
kept in \code{fit@diagnostics} (\code{vcov_ipcw}, \code{vcov_robust}) and
\code{fit@vcov_model}. With \code{cluster()} in the formula \code{"ipcw"} and \code{"robust"} are sums
over the clusters. Ignored for the other estimators.}

\item{weights}{optional case weights (every estimator), one non-negative number per row of
\code{data}. Each contribution to the log-likelihood is multiplied by its weight; integer weights give the
same fit as repeated rows. With weights that are not frequencies, use \code{robust = TRUE} (joint, constrained) or the
default \code{variance = "ipcw"} (weighted). With \code{"weighted"} the weights also enter the estimates of the
censoring and entry distributions, as in \code{\link{fg}}.}

\item{robust}{\code{"joint"} and \code{"constrained"}: \code{TRUE} gives the robust (sandwich) standard errors, also
the default when the formula has \code{cluster()}; \code{fit@vcov_model} keeps the inverse
information. With \code{"weighted"} the standard errors are chosen by \code{variance}.}

\item{cause_offset}{\code{"joint"} and \code{"weighted"}: offsets of single causes, a named list of one-sided
formulas such as \code{list("2" = ~ log(w))}; added to the \code{offset()} of the formula, which
acts on every cause. With \code{"weighted"} only the cause of interest can be named.}

\item{tvc}{\code{"joint"} and \code{"weighted"}: time-varying effects of a spline baseline, a one-sided formula such
as \code{~ x} (every cause) or a list of them named by the causes, such as
\code{list("1" = ~ x)}. Every term must also be a term of the model formula, and the causes must
have \code{baseline = "spline"}. With \code{"weighted"} only the cause of interest can be named.}

\item{censoring_strata}{\code{"weighted"} only: a one-sided formula, for example \code{~ site} or
\code{~ strata(site, sex)}, giving groups within which the censoring distribution (and, with delayed entry,
the entry distribution) is estimated separately. Default: the model \code{strata()}, as in \code{\link{fg}}.}

\item{entry_weights}{\code{"weighted"} with delayed entry only: \code{"zhang"} (default) or \code{"geskus"}, the
weights of subjects with a competing event, as in \code{\link{fg}} (see the section Delayed entry, weights,
clusters, strata, offsets and time-varying effects). Not used with a censoring model.}

\item{censoring}{\code{"weighted"} only: a one-sided formula, for example \code{~ age + sex}, for a Cox model of
the censoring time; the weights of the competing events then depend on the covariates (Fine and Gray 1999,
sec. 4). Same meaning and refusals as in \code{\link{fg}}: with delayed entry not together with
\code{strata()} or \code{censoring_strata}.}

\item{truncation}{\code{"weighted"} with delayed entry and \code{censoring} only: a one-sided formula for a Cox
model of the entry time in reversed time (Vakulenko-Lagun et al. 2022), as in \code{\link{fg}}.}

\item{init}{optional starting values on the estimation scale, one for each parameter of \code{coef(fit)}, in its order.}

\item{max_iter, tol}{iteration limit and convergence tolerance.}

\item{threads}{number of threads (a whole number from 1 to 1024, default 2) for the sums over the subjects; the results do not
depend on it. It has an effect from 2048 subjects on. The work is shared in 8 parts (from 9216 subjects on one part per 1024
subjects, at most 64), so more threads than parts give nothing. The default is 2 because packages on CRAN may not use more
unasked; \code{parallel::detectCores()} shows how many logical processors the computer has.}
}
\value{
An S7 object of class \code{DirectCIFFit}. Coefficients are named \code{"<cause>:<term>"};
\code{fit@diagnostics} reports how many subjects have fitted incidences adding up to more than 1.

Methods:
\tabular{ll}{
  \code{print(fit)}, \code{summary(fit)} \tab effects per cause (sHR or OR) with intervals,
    baseline parameters, \code{Reading:} lines \cr
  \code{\link{estimates}(fit)}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik},
    \code{AIC}, \code{BIC}, \code{nobs} \tab extractors \cr
  \code{predict(fit, newdata, times, cause)} \tab cumulative incidence; \code{times = Inf} gives
    the long-term incidence \cr
  \code{predict(fit, newdata, times, cause, type = "rmtl")} \tab restricted mean time lost to the cause up to
    each of \code{times}, \eqn{\int_0^\tau F_k(t \mid z)\,dt} (Conner and Trinquart 2021), with delta-method
    standard errors (\code{se = TRUE}) \cr
  \code{plot(fit)}, \code{\link{cif_plot}}, \code{\link{cif_data}} \tab cumulative incidence
    curves \cr
}
}
\description{
Models the cumulative incidence of every cause directly with a parametric form, following Jeong
and Fine (2006, 2007):
\deqn{F_k(t \mid z) = 1 - \{1 + \alpha_k e^{\beta_k^\top z} u_k(t)\}^{-1/\alpha_k},}
a generalized odds-rate model in which \eqn{\alpha_k \to 0} gives proportional subdistribution
hazards (the Fine-Gray model with a parametric baseline) and \eqn{\alpha_k = 1} proportional odds
of the cumulative incidence. Three estimators are available: the full likelihood of all causes,
a weighted estimator for one cause, and a constrained model for two or more causes whose
incidences add up to one. The joint and weighted estimators also take delayed entry, case weights, clusters, strata,
offsets and time-varying effects of a spline baseline; the weighted estimator also takes censoring groups and Cox models
for the censoring and entry times, with the same arguments as \code{\link{fg}}. The constrained model takes delayed
entry, case weights and clusters.

\strong{Use it when} smooth, parametric cumulative incidences are wanted (extrapolation, the
long-term incidence \eqn{F_k(\infty)}, health-economic models), when the effect is better described
on the odds scale, or when all causes are to be modelled together with coherent predictions.
\strong{Use something else when} no assumption on the shape of the incidence is wanted:
\code{\link{fg}}; or the question is about rates: \code{\link{csc}}.
}
\details{
\subsection{Estimators}{
\describe{
  \item{\code{"joint"}}{all causes jointly by the full likelihood of Jeong and Fine (2006, 2007):
    events of cause \eqn{k} contribute \eqn{f_k(t)}, censored subjects
    \eqn{1 - \sum_k F_k(t)}. Efficient when every cause is modelled correctly; appropriate when a
    share of the subjects never fails (the incidences level off below a total of one).}
  \item{\code{"weighted"}}{the cause of interest alone. Subjects who fail from a competing cause
    enter through the Kaplan-Meier estimate of the censoring distribution, as in Fine and Gray
    (1999), so no model for the other causes is needed (Geskus 2011; Lambert, Wilkes and
    Crowther 2017). The likelihood is that of the weighted counting-process rows of the subdistribution,
    cut at every jump of the weights and continued to the largest observed time; with delayed entry,
    censoring groups or a censoring model the weights are those of \code{\link{fg}} (section Delayed entry,
    weights, clusters, strata, offsets and time-varying effects). The weights depend on the Kaplan-Meier estimate of the censoring
    distribution, and by default (\code{variance = "ipcw"}) the standard errors account for it:
    the sandwich estimator uses, for every subject, the derivative of the total score with respect
    to a case weight of that subject with the Kaplan-Meier estimate recomputed (the infinitesimal
    jackknife), the discrete form of the correction term of Fine and Gray (1999, Sec. 3.2). It is
    computed on the exact censoring distribution also when \code{censoring_grid > 0}. The
    correction mostly concerns the baseline parameters, and with them the predicted and long-term
    incidences; for the regression coefficients it is usually small. \code{logLik} is a weighted
    pseudo-likelihood: use it only to compare links or baselines of weighted fits.}
  \item{\code{"constrained"}}{causes with asymptotes that add up to one. With two causes this is
    the model of Shi, Cheng and Jeong (2013): the cause of interest as above and
    \eqn{F_2(t \mid z) = \{1 - F_1(\infty \mid z)\} G(t)}. With \eqn{K \ge 3} causes the
    remaining long-run risk is shared among the competing causes by a multinomial logit,
    \deqn{F_k(t \mid z) = \{1 - F_1(\infty \mid z)\}\, \pi_k(z)\, G_k(t), \qquad
      \pi_k(z) = \frac{\exp(\gamma_k + \delta_k^\top z)}{\sum_{j} \exp(\gamma_j + \delta_j^\top z)},}
    with the first competing cause as reference (\eqn{\gamma = 0, \delta = 0}), so that
    \eqn{\sum_k F_k(\infty \mid z) = 1} for every \eqn{z}. The cause of interest keeps the direct
    regression model and its interpretation; the share of each competing cause can depend on the
    covariates, in the manner of the mixture model of Larson and Dinse (1985). By default
    \eqn{G_k} has no covariates; \code{timing} and \code{shape} let covariates change when the
    competing events occur (section Covariates of the time distributions). Needs a baseline with a
    plateau for the cause of interest (not \code{"weibull"}, not \code{"spline"}). Appropriate
    when every subject eventually fails from one of the causes.}
}
}
\subsection{Baseline families}{
Baseline families (\code{baseline}) and their parameters on the scale used for estimation:
\describe{
  \item{\code{"gompertz"}}{\eqn{u(t) = \tau (e^{\rho t} - 1)/\rho}; \code{rho, log_tau}. Jeong and Fine (2006).}
  \item{\code{"gompertz3"}}{three-parameter Gompertz; \code{rho, log_tau, zeta}. Haile et al. (2016).}
  \item{\code{"weibull"}}{\eqn{u(t) = (\lambda t)^\kappa}; \code{log_lambda, log_kappa}.}
  \item{\code{"mix_weibull"}, \code{"mix_loglogistic"}, \code{"mix_lognormal"}}{baseline CIF
    \eqn{F_0(t) = p\,G(t)} with \eqn{G} a Weibull, log-logistic or log-normal distribution function;
    \code{logit_p} and two parameters of \eqn{G}. Cheng (2009), Larson and Dinse (1985).}
  \item{\code{"logistic3"}}{modified three-parameter logistic baseline CIF; \code{log_b, c, logit_p}.
    Cheng (2009), Shi, Cheng and Jeong (2013).}
  \item{\code{"spline"}}{\eqn{\log u(t)} a restricted cubic spline in \eqn{\log t} with \code{df}
    degrees of freedom; \code{gamma0, gamma1, ...}. Royston and Parmar (2002), Mozumder et al. (2018).}
}
For baselines given as a CIF (the mixtures and \code{"logistic3"}) the baseline is the CIF at \eqn{z = 0}, and the model itself
depends on the origin of the covariates: centre continuous covariates. A covariate far from 0 (mean above 16 standard
deviations, such as a calendar year) gives a warning. The other families absorb a shift of the covariates: the model does not
depend on their origin, and covariates far from 0 are centred during the fit.
}
\subsection{Coherence and convergence}{
The published models do not force \eqn{\sum_k F_k \le 1}. By default the model is fitted as
published and \code{fit@diagnostics} reports how many subjects have a fitted sum above 1 within
follow-up and at infinity. \code{constraint = TRUE} keeps the sum below 1 within follow-up.

A fit is reported as converged only at a stationary point with a positive definite information
matrix. Families with a plateau are not identified when the data show no plateau; such fits
are flagged and their standard errors should not be used.
}
}
\section{Delayed entry, weights, clusters, strata, offsets and time-varying effects}{

These are available with the joint estimator (\code{estimation = "joint"}), all but delayed entry also with
interval-censored data, and with the weighted estimator (\code{estimation = "weighted"}; \code{robust} excepted, the
variance is chosen by \code{variance}). The constrained estimator takes delayed entry, case weights, \code{robust} and
clusters, and refuses strata, offsets and time-varying effects with a message (its time distributions take covariates
through \code{timing} and \code{shape}). The items below describe the joint estimator; the weighted and constrained
estimators are described after them.
\describe{
  \item{Delayed entry}{a subject who enters at time \eqn{e_i} is observed only because no event occurred
    before \eqn{e_i}. Every contribution of the joint likelihood (an event, a censored time, an interval) is
    divided by \eqn{S(e_i) = 1 - \sum_k F_k(e_i \mid z_i)}, the conditioning of Klein and Moeschberger
    (2003, Sec. 3.5) applied to the likelihood of Jeong and Fine (2006, 2007). The combination is an
    extension (ADR-027), validated by a simulation study (section Validation). With heavy truncation a
    fit may fail to converge when the fitted sum of the incidences reaches 1 just after the entry time
    of a subject with an event (the likelihood is not bounded there); such fits are flagged.}
  \item{Case weights and clusters}{\code{weights} multiply the log contributions. \code{robust = TRUE},
    or \code{cluster(id)} in the formula, give the sandwich variance
    \eqn{H^{-1} (\sum_c U_c U_c^\top) H^{-1}} over the clusters \eqn{c} (Lin and Wei 1989; Therneau and
    Grambsch 2000, Sec. 7.2).}
  \item{Strata}{\code{strata(g)} gives every level of \code{g} its own baseline parameters for every
    cause (each stratum has its own baseline incidence and, for families with a plateau, its own
    plateau); the effects of the covariates and \eqn{\alpha} are common to the strata. The baseline
    parameters of the first level are the reference, and the other levels shift them
    (terms \code{"<parameter>:strata(g)=<level>"}).}
  \item{Offsets}{\code{offset(o)} in the formula adds \eqn{o_i} to the linear predictor of every cause;
    \code{cause_offset} adds offsets to single causes (ADR-026). \code{predict()} and
    \code{\link{cif_data}} need the offset variables in \code{newdata}; the typical-profile curves use
    the sample mean of the offsets.}
  \item{Time-varying effects}{with a spline baseline, \code{tvc = ~ x} lets the effect of \code{x} change
    with time: \code{x} acts on the spline coefficients \eqn{\gamma_1, \gamma_2, \ldots} of the
    baseline (terms \code{"gamma1:x"}, ...), the interaction of \code{x} with the spline of
    \eqn{\log t} on the knots of the baseline (Mozumder, Rutherford and Lambert 2018, eq. 21). The
    coefficient of \code{x} is then no longer the effect at every time; compare the curves with
    \code{\link{cif_plot}}.}
}
\strong{Weighted estimator.} The log-likelihood is
\eqn{\sum_r w_r [d_r \log \lambda_1(t_r) - \{\Lambda_1(t_r) - \Lambda_1(s_r)\}]} over rows \eqn{(s_r, t_r]} with
\eqn{\Lambda_1 = -\log(1 - F_1)}: one row \eqn{(e_i, X_i]} of weight \eqn{v_i} (the case weight) for every subject
without a competing event, and for a subject with a competing event at \eqn{X_i} rows from \eqn{X_i} to the largest
observed time, cut at every jump of the weight \eqn{v_i W(t) / W(X_i-)} (Fine and Gray 1999, sec. 3; Geskus 2011).
\describe{
  \item{Weights}{without entry \eqn{W = G}, the Kaplan-Meier estimate of the censoring distribution (failures before
    censorings at a tie). With delayed entry, \code{entry_weights = "zhang"} (default) uses
    \eqn{W(t) = b(t) / S(t-)}, with \eqn{b(t)} the weighted number at risk and \eqn{S} the left-truncated
    product-limit estimate of the time to any event (Zhang, Zhang and Fine 2011, eq. 5), and \code{"geskus"}
    \eqn{W(t) = G(t-) H(t)}, with \eqn{H} the product-limit estimate of the entry distribution in reversed time
    (Geskus 2011). The two give the same estimates unless the set of subjects at risk empties at some time while
    other subjects enter later; then the entry distribution cannot be estimated across that time and the two are
    different estimators, as in \code{\link{fg}}. At a tie of a censoring and an event the \code{"geskus"}
    estimate of \eqn{G} counts the events before the censorings (as without entry), whereas \code{fg()} counts
    them in the risk set of the censoring; the two coincide without such ties.}
  \item{Censoring groups and models}{\code{censoring_strata} (default: the model strata) estimates the weights
    within groups; what remains of the weight at the last observation of a group ends there.
    \code{censoring = ~ z} replaces \eqn{G} by a Cox model of the censoring time, one Breslow
    baseline per group (Fine and Gray 1999, sec. 4; Scheike and Zhang 2011); with delayed entry every row then
    starts at 0 with the case weight \eqn{1 / H(Y_i \mid z_i)}, \eqn{H} the entry distribution, marginal or from
    \code{truncation = ~ z} (Vakulenko-Lagun et al. 2022), exactly as in \code{\link{fg}}; the nuisance fits are
    those of \code{fg()} (\code{fit@cens_coefficients}, \code{fit@trunc_coefficients}).}
  \item{Case weights, clusters, strata, offsets and time-varying effects}{as for the joint estimator, for the cause
    of interest.}
  \item{Standard errors}{\code{variance = "ipcw"} is the infinitesimal jackknife of every case weight with every
    estimated weight recomputed (Kaplan-Meier estimates, the entry distribution, the Cox models), summed over the
    clusters: \eqn{H^{-1} \{v_k s_k + \sum_r (\partial w_r / \partial v_k) s_r\}}. Without entry, groups and
    models it is the correction of Fine and Gray (1999, sec. 3.2); with them it is an extension of the device of
    Zhang, Zhang and Fine (2011, App. B) and Bellach et al. (2020, Suppl. S1) to the parametric likelihood (ADR-028),
    validated by a numerical jackknife and a simulation study (section Validation). \code{"robust"} treats the
    weights as known.}
}
\strong{Constrained estimator.} With delayed entry every contribution of the likelihood of Shi, Cheng and Jeong
(2013, eq. 5 and 7) (a cause 1 event, a competing event, a censored time) is divided by
\eqn{S(e_i) = 1 - F_1(e_i \mid z_i) - \{1 - F_1(\infty \mid z_i)\} \sum_k \pi_k(z_i) G_k(e_i)}, the censored
term at the entry time; the authors name left truncation as a direct extension without a formula, and the conditioning
is that of Klein and Moeschberger (2003, Sec. 3.5), as for the joint model (an extension, ADR-029, validated by a
simulation study; section Validation). Case weights multiply the log contributions; \code{robust = TRUE} or
\code{cluster(id)} give the sandwich over the clusters (Lin and Wei 1989), and \code{fit@vcov_model} keeps the inverse
information. Without these options the fit is the same as in earlier versions.
}

\section{Interpreting the coefficients}{

\describe{
  \item{PH link}{\eqn{e^\beta} is a \strong{subdistribution hazard ratio}, read as in
    \code{\link{fg}}: its direction is that of the effect on the cumulative incidence.}
  \item{PO link}{\eqn{e^\beta} is an \strong{odds ratio of the cumulative incidence}: the odds
    \eqn{F_k(t)/\{1 - F_k(t)\}} are multiplied by \eqn{e^\beta} at every time. OR 1.8 means 80\%
    higher odds of having had the event by any time.}
  \item{GOR link}{\eqn{\alpha} between the two; the effect is on the scale
    \eqn{\log[\{(1 - F)^{-\alpha} - 1\}/\alpha]}. Test PH or PO against it with \code{\link{link_test}}, compare
    links with \code{AIC()}, and report the effect on the incidence itself.}
  \item{Baseline parameters}{describe the incidence at \eqn{z = 0}; centre continuous covariates
    so that this is a typical subject.}
  \item{Shares (constrained model, three or more causes)}{\code{share_} coefficients of cause
    \eqn{k}: \eqn{e^{\delta}} is an \strong{odds ratio of failing from cause \eqn{k} rather than
    from the reference competing cause}, among subjects who do not fail from the cause of interest;
    \code{share_(Intercept)} is that log odds at \eqn{z = 0}. The effect of a covariate on the
    incidence of a competing cause combines its effect on the cause of interest (through
    \eqn{1 - F_1(\infty \mid z)}) and on the share; \code{predict()} gives the incidences.}
  \item{Time ratios (constrained model, \code{timing})}{\code{time_} coefficients of cause
    \eqn{k}: \eqn{e^{\eta}} is a \strong{time ratio}: among subjects who fail from cause \eqn{k},
    a one-unit increase of the covariate multiplies the time to the event by \eqn{e^{\eta}}
    (TR > 1: later events). It does not change how many fail from cause \eqn{k} in the long run.}
  \item{Shape effects (\code{shape})}{\code{shape_} coefficients: \eqn{e^{\zeta}} multiplies the
    shape parameter of \eqn{G_k} (\eqn{\kappa} for the Weibull and log-logistic forms,
    \eqn{\sigma} for the log-normal form, the steepness for the modified logistic form).}
}
The long-term incidence \code{predict(fit, newdata, times = Inf)} is often the most useful
summary with plateau families. A sentence for a report: \emph{"In a direct Gompertz model for
the cumulative incidence of relapse (proportional odds), treatment reduced the odds of relapse by
35\% (OR 0.65, 95\% CI 0.48 to 0.88); the predicted long-term incidence was 28\% versus 37\%."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{The baseline family fits}{\code{plot(fit)} and \code{cif_plot(fit, type = "unadjusted")}
    compare the fitted incidences with the non-parametric \code{\link{aj}} estimate; compare
    families and links with \code{AIC()} (joint fits; for weighted fits, the pseudo-likelihood); test the PH or PO link
    against the generalized odds-rate link with \code{\link{link_test}} (fits with \code{link = "GOR"}).}
  \item{A plateau for plateau families}{without one in the data, \eqn{F_k(\infty)} is not
    identified; such fits are flagged as not converged.}
  \item{Joint estimation models every cause}{a wrong model for one cause can bias the other;
    the weighted estimator avoids this for the cause of interest.}
  \item{Weights of the weighted estimator}{the censoring (and, with delayed entry, the entry) times do not depend
    on the event times; their distribution is the same within each censoring group, or follows the Cox model given by
    \code{censoring} (and \code{truncation}). When censoring depends on a covariate, give it in \code{censoring} or
    \code{censoring_strata}; compare with \code{\link{fg}} fitted with the same weights.}
  \item{Delayed entry}{the entry times are independent of the event times given the covariates (all estimators). Fits
    that ignore the entry times are biased (section Validation).}
  \item{Small samples, constrained model}{with \eqn{n \le 500} and many parameters (three causes, Weibull \eqn{G_k},
    \code{timing}) the Wald intervals of the shape parameters of \eqn{G_k}, of \eqn{\rho} and of the time ratios can
    cover 89 to 93\%, with or without delayed entry; bootstrap intervals or fewer parameters are then safer.}
}
}

\section{Messages and common problems}{

\itemize{
  \item "no events" or "no events of cause ...": the cause of interest (or, with
    \code{estimation = "constrained"}, a competing cause) has no events in the data.
  \item "unknown baseline: ...": the family names are listed in the message.
  \item "no events of cause ...; number the causes of the data 1, 2, ... without a gap": the joint estimator models every
    cause up to the largest status. "weights: the events of cause ... have the weight 0": the cause has no information left.
  \item A warning that a covariate "lies far from 0 in the data": see Baseline families; use for example \code{I(year - 2000)}.
  \item "estimation = "constrained" needs at least two causes" and "... needs a baseline with a
    plateau (not weibull or spline)": the constrained estimator models the competing causes through
    distributions with a plateau.
  \item "a time of 0 is not possible with cond = ...": only \code{cond = "logistic"}, together with the baselines \code{"gompertz"},
    \code{"gompertz3"} and \code{"logistic3"}, is defined at time 0. Use it, or correct the times.
  \item "timing and shape ... are for estimation = "constrained"" and "... must also be a term of
    the model formula": covariates of the time distributions are a subset of the model covariates.
  \item "interval-censored data (Interval()) are fitted with estimation = "joint"".
  \item A warning "cause ...: ... events for the ... parameters of its time distribution" means that
    a competing cause has too few events for its distribution; choose a simpler family with
    \code{cond}.
  \item A warning "the variance with the censoring term could not be computed; the robust variance is
    used": the weighted estimator fell back to the sandwich variance without the censoring term.
  \item A fit flagged as not converged usually means that the data show no plateau for a plateau
    family (see the assumptions above): try \code{baseline = "weibull"} or \code{"spline"}. With
    delayed entry and heavy truncation it can also mean that the fitted sum of the incidences reaches 1
    just after the entry time of a subject with an event: try \code{constraint = TRUE}, a baseline with
    a plateau, or fewer parameters.
  \item With \code{estimation = "constrained"}, \dQuote{information matrix not positive definite} is followed by the
    parameters of the time distribution of the other causes with their estimates. A value far from the
    others means that the likelihood is flat there. The usual case is \code{cond = "logistic"} with a cause whose
    timing is close to exponential: the modified logistic distribution approaches the exponential distribution only as
    \code{c} tends to minus infinity, so the likelihood has no maximum. The parameter is then named (for example
    \code{2:c runs to minus infinity}) when \eqn{e^{bc} < 10^{-4}}, where the two distributions agree to
    four digits. Use \code{cond = "weibull"}, which contains the exponential distribution
    (\code{log_kappa} equal to 0).
  \item "strata() is available with estimation = "joint" or "weighted" only" (and the same for \code{tvc}): the
    constrained model has no stratified baseline or time-varying effects; its time distributions take covariates
    through \code{timing} and \code{shape}. "offset() and cause_offset are not available with estimation =
    "constrained"".
  \item "censoring_strata, entry_weights, censoring, truncation ... are for estimation = "weighted"": the joint and
    constrained estimators have no censoring or entry weights.
  \item "robust = TRUE is for estimation = "joint" or "constrained"": with the weighted estimator use \code{variance}.
  \item "cause_offset: with estimation = "weighted" only cause ... is modelled" and the same for \code{tvc}: an
    offset or time-varying effect of another cause has no parameter to act on.
  \item "truncation = ~ ... needs delayed entry", "truncation = ~ ... needs a censoring model as well",
    "censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet",
    "the Cox model for the censoring time did not converge": as in \code{\link{fg}}.
  \item "tvc: time-varying effects need baseline = "spline"", "tvc: ... must also be a term of the
    model formula".
  \item "newdata must contain the variables of offset(...)" and "newdata does not have the strata
    variable(s)": predictions of a model with offsets or strata need those variables.
  \item "weights must be finite and non-negative", "weights must have one value per row of data".
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
    \code{BIC}, \code{nobs}, \code{predict} (with \code{se = TRUE} for the delta-method standard errors;
    \code{type = "rmtl"} for the restricted mean time lost, every estimator and modifier),
    \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (= \code{\link{cif_plot}}), \code{formula},
    \code{model.matrix}, \code{update}, \code{anova} for the full-likelihood fits.}
  \item{Curves}{\code{\link{cif_data}}, \code{\link{cif_plot}}.}
  \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
  \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}}
    (a formula with \code{strata()} or \code{offset()} is fitted by the joint and weighted models and left out, with
    the reason, for the constrained model; \code{cluster()} is accepted by every direct model; delayed entry is
    refused by \code{compare_models()} with a message).}
  \item{Tests of the link}{\code{\link{link_test}} (joint and weighted fits with \code{link = "GOR"}; the constrained
    model has no \eqn{\alpha} and is refused).}
  \item{Cumulative-residual check}{\code{\link{cum_resid_test}} (joint fits with exact times: the score process over
    time for effects that change with follow-up; weighted and constrained fits are refused for now).}
  \item{Sources}{\code{\link{sx_references}(fit)}.}
  \item{Refused, with a message}{\code{residuals()} (use \code{predict()} for the fitted cumulative incidence);
    \code{\link{ph_test}} and \code{\link{time_effects}}, which need a hazard model with a partial likelihood.}
}
}

\section{Validation}{

There is no other implementation of these models in R to compare with. The log-likelihoods,
scores and information matrices were checked against independent code and numerical
differentiation, and the fast evaluation of the weighted estimator against the direct
evaluation of every (subject, censoring time) pair to \eqn{10^{-9}}. In a Monte Carlo study of the
validation suite (\url{https://github.com/stats9/SurvX}, directory \code{validation}; 1000
replications, \eqn{n} = 200 to 1000, PH and PO links, all three estimators) the standard errors
matched the empirical standard deviation (ratio 0.93 to 1.04) and the 95\% intervals covered 93.2
to 95.8\%. On \eqn{n = 20000}, a joint fit
takes about 0.4 s and a weighted fit 0.1 s. These are times with two threads
(argument \code{threads}).
The variance with the censoring term (\code{variance = "ipcw"}) agrees with an independent
implementation of the formula to \eqn{10^{-10}} for every baseline family and link, and with the
exact infinitesimal jackknife, the numerical derivative of the estimate with respect to case
weights with the Kaplan-Meier estimate recomputed, to the accuracy of the numerical derivative.
The constrained model with \eqn{K \ge 3} causes reproduces the two-cause model exactly for
\eqn{K = 2}; its log-likelihood agrees with independent code to \eqn{10^{-12}}, its score and
information with numerical differentiation to \eqn{10^{-9}}; in 300 simulated data sets with
three causes (\eqn{n = 800}) the bias of every parameter was below 0.01, the ratio of mean
standard error to empirical standard deviation 0.94 to 1.03, and the coverage of the 95\%
intervals 93.7 to 95.7\%.

Joint model with delayed entry, weights, clusters, strata, offsets and time-varying effects: the
log-likelihood agrees with independent code written from the model definition to \eqn{10^{-11}},
the model and robust standard errors with numerical differentiation to \eqn{4 \times 10^{-6}}
(\eqn{10^{-3}} for an ill-conditioned spline fit, limited by the finite differences); integer weights
reproduce repeated rows to \eqn{10^{-15}} and an offset \eqn{b_0 z} moves the coefficient of \eqn{z}
by \eqn{b_0} to \eqn{10^{-11}}; without these options the results are identical, digit for digit,
to those of earlier versions. In a simulation study of delayed entry (1000 replications, PH and PO
links, \eqn{n} = 200 and 500, 26 to 54\% of the subjects truncated) the bias was at most 0.063, the
ratio of mean standard error to empirical standard deviation 0.93 to 1.05 and the coverage of the
95\% intervals 93.5 to 97.2\%; ignoring the entry times gave coverage of 0 to 7\% for the
baseline parameters. No other package fits this model with delayed entry.

Weighted estimator with delayed entry, weights, clusters, strata, offsets, time-varying effects, censoring groups and
censoring and entry models (ADR-028): without these options the estimates and log-likelihood equal those of earlier
versions to \eqn{10^{-9}} and the variances to \eqn{10^{-7}} (tests); the log-likelihood agrees with independent code
that builds the weighted rows explicitly to \eqn{2 \times 10^{-15}} (Kaplan-Meier weights, 48 scenarios, and data whose risk set
empties) and \eqn{1.2 \times 10^{-12}} (Cox models, 32 scenarios, nuisance models by \code{survival::coxph}); integer
weights reproduce repeated rows to \eqn{7 \times 10^{-14}}; the censoring and entry models equal those of
\code{\link{fg}}. The \code{"ipcw"} variance agrees with a numerical jackknife (every weight and Cox model refitted)
to \eqn{3 \times 10^{-9}} in nine settings. In a simulation study (1000 replications, Gompertz PH and PO, \eqn{n} = 200
and 500, 32 to 61\% truncated, both kinds of entry weights) the bias was at most 0.012, the ratio of the \code{"ipcw"}
standard error to the empirical standard deviation 0.93 to 1.00 and the coverage of the 95\% intervals 93.3 to 95.7\%;
2 of 48 coverages were 93.3\% (PO link, \eqn{n} = 200): in small samples with the PO link the intervals can be slightly
too narrow. Ignoring the entry times gave coverage 0\% for the baseline parameters. No other package fits a
parametric subdistribution model with entry or covariate-dependent censoring weights; \code{\link{fg}} with the same
weights gives close regression coefficients.

Constrained model with delayed entry, weights and clusters (ADR-029): the log-likelihood agrees with independent code
written from the model definition to \eqn{2.4 \times 10^{-14}}, the estimates to \eqn{10^{-6}} and the model and
robust variances to \eqn{2.5 \times 10^{-8}}; score and information agree with numerical differentiation to
\eqn{2 \times 10^{-6}}; integer weights reproduce repeated rows to \eqn{4 \times 10^{-12}}; without these options the
results are identical, digit for digit, to those of earlier versions. In a simulation study (1000 replications; two
causes with a logistic \eqn{G_2}, and three causes with Weibull \eqn{G_k} and a \code{timing} covariate; 26 to 70\%
truncated) the bias was at most 0.027 (\eqn{n} = 500) and 0.009 (\eqn{n} = 2000), the ratio of mean standard error
to empirical standard deviation 0.94 to 1.04, and the coverage of the 95\% intervals 91.5 to 95.9\% at \eqn{n} = 500
and 93.6 to 96.1\% at \eqn{n} = 2000 (model and robust variance); at \eqn{n} = 200 it was 89 to 96\%, the same with
and without truncation (see Assumptions). Ignoring the entry times gave coverage of 0 to 30\% for the baseline
parameters and those of \eqn{G_k}. No other package fits this model with delayed entry.

Restricted mean time lost (\code{predict(type = "rmtl")}): the integral of the fitted incidence by Gauss-Legendre
quadrature, refined where the incidence rises steeply, agrees with \code{stats::integrate()} of the predicted incidence to \eqn{4 \times 10^{-15}} for 15 fits
(the three estimators, Gompertz, Weibull and spline baselines, PH, PO and GOR links, strata, offsets, time-varying
effects, entry and weights, two and three causes), and its delta-method standard error agrees with a numerical delta
method to \eqn{3 \times 10^{-9}} (relative). In data drawn from a GOR model (\eqn{n} = 2000 and 20000) the
weighted fit gave values within 1.7 standard errors of the true restricted mean time lost and within 0.004 of the
non-parametric \code{\link{rmtl}} at \eqn{n} = 20000. No other package computes it from these models.
}

\section{Covariates of the time distributions}{

In the constrained model the covariates act on the long-run risk of the cause of interest and on
the shares of the competing causes, but by default not on when the competing events occur. When
they do (older patients die of other causes sooner, for example), \code{timing} makes
\eqn{G_k} an accelerated failure time model,
\deqn{G_k(t \mid z) = G_{k0}\{t\, e^{-\eta_k^\top z}\},}
and \code{shape} lets the shape of \eqn{G_{k0}} depend on covariates as well. Every
\eqn{G_k(\cdot \mid z)} is a distribution function, so the incidences still add up to one at
infinity for every covariate value, and the long-run risks and shares keep their meaning; only the
timing of the competing events changes. The model without these covariates is nested in the model
with them: it is fitted first, and the fit with them starts from it, so its log-likelihood is never
lower; compare the two with \code{AIC()} or a likelihood ratio test. The parameters of \eqn{G_k}
describe \eqn{G_k} at zero values of its covariates; the fit itself uses centred covariates, which
does not change the estimates. Each time ratio or shape effect is a parameter of the time
distribution of one cause and is informed mainly by the events of that cause (and by
the censored subjects): a warning is given when a cause has fewer than 10 events per parameter of its time distribution. A shape
effect needs more events than a time ratio.

Validation: the log-likelihood agrees with independent code written from the model definition to
\eqn{10^{-15}} for all four forms of \eqn{G_k}, the score and information with numerical
differentiation to \eqn{10^{-8}}, and the maximum and its covariance with a general-purpose
optimiser of the same likelihood; without these covariates the results are identical, digit for
digit, to those of the model without them. In simulations from the model (\eqn{n = 1000}, two to
four causes, time ratios and shape effects) the bias was below 0.26 standard deviations for every
parameter, the ratio of mean standard error to empirical standard deviation 0.83 to 1.06 (0.93 to
1.10 with \eqn{n = 4000}) and the coverage of the 95\% intervals 91 to 97\%.
}

\section{Interval-censored data}{

When the time of the event is only known to lie between two visits but its type is known
(\code{\link{Interval}(left, right, cause = )}), the joint likelihood uses
\eqn{F_k(R) - F_k(L)} for an event of cause \eqn{k} in \eqn{(L, R]} (\eqn{F_k(R)} when
\eqn{L = 0}), \eqn{1 - \sum_k F_k(L)} for a subject event-free at the last visit \eqn{L} and the
density for exact times (Hudgens, Satten and Longini 2001 for the likelihood; the direct parametric
models of Jeong and Fine 2006, 2007 for \eqn{F_k}). Only \code{estimation = "joint"} is available
(the weighted and constrained estimators need exact times). The fit starts from the fit to the
midpoints of the intervals. Predictions, \code{estimates()} and \code{\link{cif_plot}} work as
usual; the Aalen-Johansen reference and the numbers at risk are not drawn, as they are not defined
for these data.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(2)
n <- 400
d <- data.frame(x = rbinom(n, 1, 0.5))
t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))

## 1. joint Gompertz model for both causes, proportional subdistribution hazards
fit <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH")
fit
predict(fit, data.frame(x = 0:1), times = c(1, 2, Inf))    # Inf: long-term incidence
# time lost to cause 1
predict(fit, data.frame(x = 0:1), times = c(2, 4), type = "rmtl", se = TRUE)

## 2. proportional odds, and comparison of the links
fpo <- directcif(Event(time, status) ~ x, d, link = "PO")
AIC(fit, fpo)

## 3. cause 1 alone, without a model for cause 2
directcif(Event(time, status) ~ x, d, estimation = "weighted", cause = 1)

## 4. two causes whose incidences add up to one at infinity
fc <- directcif(Event(time, status) ~ x, d, estimation = "constrained", cause = 1, cond = "weibull")
nd <- data.frame(x = 0:1)
predict(fc, nd, times = Inf, cause = 1) + predict(fc, nd, times = Inf, cause = 2)

## 5. three causes: the competing causes share the remaining long-run risk
d3 <- d
d3$status[d3$status == 2 & runif(n) < 0.4] <- 3
f3 <- directcif(Event(time, status) ~ x, d3, estimation = "constrained", cause = 1,
                cond = "weibull")
f3
rowSums(sapply(1:3, function(k) predict(f3, nd, times = Inf, cause = k)))

## 6. x also changes when the competing events occur (time ratio of cause 2 and 3 events)
f4 <- directcif(Event(time, status) ~ x, d3, estimation = "constrained", cause = 1,
                cond = "weibull", timing = ~ x)
f4
AIC(f3, f4)

## 7. delayed entry, strata and a robust variance over clusters (joint model)
d$entry <- runif(n, 0, 0.3) * (d$time > 0.3)
d$g <- rep(c("a", "b"), length.out = n); d$id <- rep(seq_len(n / 4), 4)
fe <- directcif(Event(time, status, entry = entry) ~ x + strata(g) + cluster(id), d)
fe
predict(fe, data.frame(x = 0:1, g = "b"), times = 2)

## 8. a time-varying effect of x on cause 1 (spline baseline)
ft <- directcif(Event(time, status) ~ x, d, baseline = "spline", tvc = list("1" = ~ x))
cif_plot(ft, newdata = data.frame(x = 0:1), cause = 1, risk.table = FALSE)

## 9. cause 1 alone with delayed entry, censoring groups and clusters (weighted estimator)
fw <- directcif(Event(time, status, entry = entry) ~ x + cluster(id), d, estimation = "weighted",
                censoring_strata = ~ g, entry_weights = "geskus")
fw
directcif(Event(time, status) ~ x, d, estimation = "weighted", censoring = ~ x)   # censoring model

## 10. the constrained model with delayed entry, case weights and clusters
d$w <- rep(1:2, length.out = n)
fce <- directcif(Event(time, status, entry = entry) ~ x + cluster(id), d,
                 estimation = "constrained", cond = "weibull", weights = d$w)
fce
}
\references{
Jeong J-H, Fine JP (2006) Direct parametric inference for the cumulative incidence function.
J R Stat Soc C 55:187-200.

Jeong J-H, Fine JP (2007) Parametric regression on cumulative incidence function.
Biostatistics 8:184-196.

Cheng Y (2009) Modeling cumulative incidences of dementia and dementia-free death using a novel
three-parameter logistic function. Int J Biostat 5(1), Article 29.

Shi H, Cheng Y, Jeong J-H (2013) Constrained parametric model for simultaneous inference of two
cumulative incidence functions. Biom J 55:82-96.

Larson MG, Dinse GE (1985) A mixture model for the regression analysis of competing risks data.
J R Stat Soc C 34:201-211.

Haile SR, Jeong J-H, Chen X, Cheng Y (2016) A 3-parameter Gompertz distribution for survival data
with competing risks, with an application to breast cancer data. J Appl Stat 43:2239-2253.

Royston P, Parmar MKB (2002) Flexible parametric proportional-hazards and proportional-odds
models for censored survival data. Stat Med 21:2175-2197.

Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
J Am Stat Assoc 94:496-509.

Geskus RB (2011) Cause-specific cumulative incidence estimation and the Fine and Gray model under
both left truncation and right censoring. Biometrics 67:39-49.

Lambert PC, Wilkes SR, Crowther MJ (2017) Flexible parametric modelling of the cause-specific
cumulative incidence function. Stat Med 36:1429-1446.

Mozumder SI, Rutherford MJ, Lambert PC (2018) Direct likelihood inference on the cause-specific
cumulative incidence function: a flexible parametric regression modelling approach.
Stat Med 37:82-97.

Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
2nd ed. Springer, New York.

Zhang X, Zhang MJ, Fine J (2011) A proportional hazards regression model for the subdistribution with right
censored and left truncated competing risks data. Stat Med 30:1933-1951.

Bellach A, Kosorok MR, Gilbert PB, Fine JP (2020) General regression model for the subdistribution of a competing
risk under left-truncation and right-censoring. Biometrika 107:949-964.

Scheike TH, Zhang MJ (2011) Analyzing competing risk data using the R timereg package. J Stat Softw 38(2):1-15.

Vakulenko-Lagun B, Qian J, Chiou SH, Wang N, Betensky RA (2022) Nonparametric estimation of the survival
distribution under covariate-induced dependent truncation. Biometrics 78:1390-1401.

Lin DY, Wei LJ (1989) The robust inference for the Cox proportional hazards model. J Am Stat
Assoc 84:1074-1078.

Therneau TM, Grambsch PM (2000) Modeling Survival Data: Extending the Cox Model. Springer,
New York.

Conner SC, Trinquart L (2021) Estimation and modeling of the restricted mean time lost in the presence of competing
risks. Stat Med 40:2177-2196.

All references: \code{sx_references("directcif")}.
}
\seealso{
\code{\link{Interval}}, \code{\link{turnbull}};
\code{\link{fg}} (semi-parametric Fine-Gray), \code{\link{csc}}, \code{\link{aj}},
\code{\link{cif_plot}}, \code{\link{predict.SurvX}}, \code{\link{link_test}}, \code{\link{cum_resid_test}}.
}
