#' Cox proportional hazards regression
#'
#' @description
#' Fits the Cox proportional hazards model: the effect of covariates on the \emph{hazard} (the
#' instantaneous rate of the event) is estimated without any assumption about the shape of the
#' baseline hazard. Ties, strata, delayed entry, time-varying covariates, case weights and correlated
#' rows (robust variance) are supported.
#'
#' \strong{Use it when} there is one type of event (status 0/1) and the question is how covariates
#' change the rate at which the event happens.
#' \strong{Use something else when}
#' \itemize{
#'   \item there are competing events (death from another cause, for example): \code{\link{csc}} for
#'     cause-specific hazards, \code{\link{fg}} or \code{\link{directcif}} for the cumulative
#'     incidence (the probability of the event by time t);
#'   \item a parametric baseline is wanted, to extrapolate beyond follow-up or to report
#'     time ratios: \code{\link{parsurv}};
#'   \item part of the population will never have the event: \code{\link{cure}};
#'   \item there are no covariates, only groups to compare: \code{\link{km}} and
#'     \code{\link{logrank_test}}.
#' }
#' @param formula a formula with \code{\link{Event}()} on the left and the covariates on the right.
#'   The forms of the left-hand side:
#'   \tabular{ll}{
#'   \code{Event(time, status)} \tab right-censored data, one row per subject \cr
#'   \code{Event(time, status, entry = entry)} \tab delayed entry (left truncation): the subject is
#'   observed from \code{entry} on \cr
#'   \code{Event(stop, status, entry = start)} \tab (start, stop] rows, for covariates that change
#'   over follow-up \cr
#'   }
#'   \code{status} must be 0 (censored) or 1 (event); \code{time} must be positive and larger than
#'   \code{entry}. On the right-hand side, numeric covariates, factors, interactions (\code{a * b}),
#'   transformations (\code{log(x)}, \code{I(age / 10)}) and splines (\code{splines::ns(x, 3)}) work
#'   as in \code{\link[stats]{lm}}. These special terms are recognised:
#'   \itemize{
#'   \item \code{strata(v1, v2, ...)}: a separate baseline hazard for every combination of the
#'   variables, with common covariate effects. Use it for a variable that violates proportional
#'   hazards and whose effect you do not need to estimate (a centre, for example).
#'   \item \code{offset(v)}: a known term added to the linear predictor, \eqn{\eta = x^\top\beta + v}
#'   (several \code{offset()} terms are summed); \eqn{v} is not estimated. Use it for a published
#'   risk score to recalibrate, a log exposure or a fixed effect. \code{predict(fit, newdata)} needs the variables of the
#'   offset in \code{newdata}. A model may consist of the offset alone, \code{~ offset(v)}: no coefficient is
#'   estimated, only the baseline of these data (the recalibration of a published score). With \code{frailty()} it enters the baseline and the linear predictor as without. \code{\link{time_effects}} carries the offset into its refits.
#'   \item \code{cluster(id)}: rows with the same \code{id} are correlated (several rows per
#'   subject in (start, stop] data, family members, recurrent events); the robust variance is
#'   then used.
#'   \item \code{tt(x)}: a time-varying coefficient for the numeric covariate \code{x}, together
#'   with the argument \code{tt}: \code{x + tt(x)} gives the log hazard ratio
#'   \eqn{\beta + \gamma g(t)} at time \eqn{t}. Use it when \code{\link{ph_test}} shows that the
#'   effect of \code{x} changes over time and that effect is of interest.
#'   \item \code{frailty(id)}: a shared gamma frailty for the clusters \code{id}; the model is
#'   fitted by its marginal likelihood and returns a \code{FrailtyFit} (see \code{\link{frailty}}).
#'   }
#' @param data a data frame containing the variables of the formula. Rows with a missing value in
#'   any of these variables are removed (the number of rows used is shown by \code{nobs()} and in the
#'   print).
#' @param ties how tied event times are handled. \code{"efron"} (default, as in
#'   \code{survival::coxph}) is more accurate when there are many ties; \code{"breslow"} is the
#'   classical approximation and gives identical results when there are no ties.
#' @param weights optional non-negative case weights, one per row of \code{data}. Integer weights act
#'   as frequency weights (a row with weight 2 counts as two identical subjects). For sampling or
#'   inverse-probability weights also set \code{robust = TRUE}: the model-based standard errors then
#'   are not valid.
#' @param robust \code{TRUE} gives the robust (sandwich) variance of Lin and Wei (1989); it changes
#'   the standard errors, intervals and tests, never the estimates. It is used automatically when
#'   \code{cluster()} is in the formula; without \code{cluster()}, every row is its own cluster.
#' @param max_iter maximum number of Newton-Raphson iterations (default 50; a well-posed model
#'   usually needs fewer than 10).
#' @param tol convergence tolerance (one number in (0, 1)): iteration stops when the relative change of the log partial
#'   likelihood is below \code{tol}.
#' @param tt the function of time \eqn{g(t)} of the \code{tt()} terms, for example
#'   \code{function(t) log(t)} (an effect that changes linearly in log time; the usual first choice),
#'   \code{function(t) t}, or \code{function(t) as.numeric(t > 2)} (a different effect after time
#'   2). A list gives one function per \code{tt()} term. Needed only with \code{tt()} terms.
#' @details
#' \subsection{The model}{
#' The hazard of subject \eqn{i} at time \eqn{t} is
#' \deqn{h_i(t) = h_0(t) \exp(\beta_1 x_{i1} + \dots + \beta_p x_{ip}),}
#' where the baseline hazard \eqn{h_0(t)} is left unspecified (Cox 1972). The coefficients are
#' estimated by maximising the partial likelihood, with the Efron (1977) or Breslow (1974) handling
#' of tied event times, by Newton-Raphson with step halving. With \code{strata()}, each stratum
#' \eqn{s} has its own \eqn{h_{0s}(t)} and the partial likelihood is the product over strata
#' (Kalbfleisch and Prentice 2002, Section 4.4). With \code{entry}, row \eqn{i} is in the risk set at
#' time \eqn{t} when \eqn{entry_i < t \le time_i}: the counting-process formulation of Andersen and
#' Gill (1982), which covers left truncation and time-varying covariates.
#' }
#' \subsection{Time-varying coefficients}{
#' With \code{tt()} terms the model is \eqn{h(t \mid x) = h_0(t)\exp\{\beta x + \gamma x g(t)\}}. Every
#' row is split at the event times inside its follow-up, and the \code{tt()} column of each piece is
#' \eqn{x\,g(t)} at the end of the piece; the partial likelihood of the split data is exactly that of
#' the model, as in \code{survival::coxph(tt = )} (Therneau and Grambsch 2000, Chapter 6). With many
#' distinct event times the split data can be large (about \eqn{n} times the number of events
#' rows); rounding the times reduces it. \code{\link{tt_effect}} gives the hazard ratio at chosen
#' times. Predictions, residuals and \code{ph_test()} are not defined for such models.
#' }
#' \subsection{Standard errors}{
#' Model-based: the inverse of the observed information matrix. Robust: \eqn{V (\sum_c U_c
#' U_c^\top) V}, with \eqn{V} the inverse information and \eqn{U_c} the score residuals summed over
#' the rows of cluster \eqn{c} (Lin and Wei 1989), in the Efron or Breslow form of the fit as in
#' \pkg{survival}. When the robust variance is used, the model-based one stays available as
#' \code{fit@vcov_model}.
#' }
#' \subsection{Baseline hazard and predictions}{
#' The cumulative baseline hazard is the Breslow (1972) estimator (in Efron form for Efron ties),
#' computed within each stratum. It refers to a subject with \emph{all covariates equal to 0}
#' (numeric covariates are not centred), so \code{predict(fit, type = "lp")} is \eqn{x^\top \hat\beta}
#' itself and predicted survival is \eqn{\exp\{-\hat H_0(t) e^{x^\top\hat\beta}\}}.
#' }
#' @section Interpreting the coefficients:
#' \itemize{
#'   \item The printed effect is the \strong{hazard ratio} \eqn{HR = e^{\beta}}: the factor by which
#'     the event rate is multiplied, at every time point, for a one-unit increase of a numeric
#'     covariate, or for a factor level compared with the reference level, \emph{with the other
#'     covariates held fixed}.
#'   \item HR = 1.50: a 50\% higher event rate; HR = 0.70: a 30\% lower event rate. HR < 1 means the
#'     event happens later on average, but the HR is \emph{not} a ratio of probabilities or of
#'     survival times. For absolute effects use \code{predict(fit, newdata, times, type =
#'     "survival")}, \code{plot(fit, newdata)} or \code{\link{rmst}}.
#'   \item The unit matters: the HR of age per year is often close to 1. Enter
#'     \code{I(age / 10)} for an HR per 10 years; the HR for \eqn{k} units is \eqn{HR^k}.
#'   \item With an interaction \code{a * b}, the coefficient of \code{a} is its effect when
#'     \code{b = 0} (or at the reference level of \code{b}); the HR of \code{a} at another value of
#'     \code{b} is \eqn{\exp(\beta_a + \beta_{ab} b)}.
#'   \item A variable in \code{strata()} gets no coefficient: its effect is absorbed into the
#'     baseline hazards.
#'   \item Proportional hazards means the HR is the same at every time. If \code{\link{ph_test}}
#'     rejects this, the printed HR is a weighted average of a time-varying effect; consider
#'     \code{strata()} for that variable, or a time-varying coefficient with \code{tt()}.
#'   \item With \code{x + tt(x)}, the row of \code{x} is the HR where \eqn{g(t) = 0} (at \eqn{t = 1}
#'     for \eqn{g = \log}) and the row of \code{tt(x)} the factor by which that HR changes per unit
#'     of \eqn{g(t)}; the print and \code{\link{tt_effect}} give the HR at chosen times, which is what
#'     to report.
#' }
#' A sentence for a report: \emph{"In a Cox model adjusted for age and stage, treatment was
#' associated with a 30\% lower hazard of death (HR 0.70, 95\% CI 0.55 to 0.89, p = 0.004)."}
#' The print gives the same reading for every covariate on its \code{Reading:} lines.
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Proportional hazards}{\code{ph_test(fit)} (Grambsch and Therneau 1994) tests every
#'     covariate and the model globally; \code{plot(ph_test(fit))} shows the estimated time-varying
#'     effect \eqn{\beta(t)}, which should be flat.}
#'   \item{Functional form of numeric covariates}{plot \code{residuals(fit, "martingale")} of a model
#'     without the covariate against that covariate; a curve suggests a transformation or a spline
#'     (Therneau, Grambsch and Fleming 1990).}
#'   \item{Outliers and fit}{\code{residuals(fit, "deviance")} (roughly symmetric around 0);
#'     \code{residuals(fit, "coxsnell")} should behave like a unit exponential sample.}
#'   \item{Independent censoring}{cannot be tested from the data: censoring must be unrelated to the
#'     risk of the event given the covariates.}
#'   \item{Enough events}{as a rule of thumb, at least about 10 events per estimated coefficient.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{WARNING: the fit did NOT converge}}{shown in the print with the reason. Usual
#'     causes: a covariate that perfectly separates events from non-events (its HR tends to 0 or
#'     infinity; check a cross-table of the covariate against status) or very few events. The scale
#'     of a covariate is not a cause: the fit works in scaled and, where needed, centred and
#'     orthogonal coordinates. Do not use the standard errors of such a fit.}
#'   \item{\code{reason: a parameter is diverging or drifts on a flat likelihood}}{the
#'     likelihood has no finite maximum for a covariate, or is almost flat, although the search
#'     has ended: the hazard ratio and its standard error are only the values at which it stopped. The print
#'     then has the line \code{NOTE: the search ended, but an estimate is not reliable}. With a robust standard error the
#'     Wald test of such a coefficient can look highly significant; it has no meaning.}
#'   \item{\code{a linear combination of the other covariates and strata}}{a covariate that is constant within
#'     the strata (or equal to a stratum indicator) has no effect that can be estimated next to the baseline hazard of every
#'     stratum; the whole model is refused. Remove the covariate, or the \code{strata()} term.}
#'   \item{\code{cox() needs a 0/1 status}}{the data have several event types; use
#'     \code{\link{csc}} or \code{\link{fg}}.}
#'   \item{\code{entry must be smaller than time for every subject}}{rows with zero or negative
#'     length; remove them or correct the times.}
#'   \item{\code{newdata has strata that are not in the data}}{\code{predict()} needs strata levels
#'     that were present in the fit.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
#'     \code{BIC}, \code{nobs}, \code{predict} (\code{\link{predict.SurvX}}), \code{residuals}
#'     (\code{\link{residuals.SurvX}}), \code{\link{estimates}}, \code{as.data.frame}, \code{plot}, \code{formula},
#'     \code{model.matrix}, \code{update}, and \code{anova} for nested Cox models fitted to the same data.}
#'   \item{Checks of the model}{\code{\link{ph_test}} (proportional hazards), \code{\link{time_effects}} (selection of
#'     time-varying effects), \code{\link{tt_effect}} (hazard ratios at chosen times with \code{tt()}).}
#'   \item{Absolute risks and causal contrasts}{\code{predict(fit, newdata, times, type = "survival")};
#'     \code{\link{adjusted_risk}} (standardised risks under each treatment).}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}},
#'     \code{\link{model_scan}}.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{\link{cif_data}} and \code{\link{cif_plot}}: a Cox model of one event type has no
#'     cumulative incidence of competing causes (use \code{predict(type = "survival")} or \code{plot(fit)}). With
#'     \code{frailty()} several of these are refused; see \code{\link{frailty}}.}
#' }
#' @section Validation:
#' Agreement with \code{survival::coxph} (\pkg{survival} 3.8) in the validation suite of the package
#' (\url{https://github.com/stats9/SurvX}, directory \code{validation}), over 82 simulated and real data
#' sets (\code{lung}, \code{veteran}, \code{colon}; up to \eqn{n = 20000}) with and without ties, strata,
#' (start, stop] rows, clusters and case weights, 438 fits in all: coefficients to
#' \eqn{7 \times 10^{-7}}, model-based and robust variances to \eqn{4 \times 10^{-9}}, log partial
#' likelihood to a relative \eqn{4 \times 10^{-8}}; predicted survival (\code{survfit.coxph}),
#' martingale, deviance and scaled Schoenfeld residuals to \eqn{10^{-8}}. In a Monte Carlo study (1000
#' replications, \eqn{n} = 200, 500, 1000), with strata, delayed entry and time-varying covariates,
#' the standard errors matched the empirical standard deviation of the estimates (ratio 0.95 to 1.05)
#' and the 95\% intervals covered 93.4 to 96.1\%. A fit on \eqn{n = 10000} takes about 0.01 s
#' (\code{coxph}: 0.03 s).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{CoxFit}. Its main slots (read with \code{@}): \code{coefficients},
#' \code{vcov} (robust when requested), \code{vcov_model}, \code{loglik}, \code{loglik_null} (no
#' covariates), \code{n} (rows used), \code{nevent}, \code{iterations}, \code{converged},
#' \code{ties}, \code{robust}, \code{strata_levels}, \code{model_call} (also \code{getCall(fit)}).
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)}, \code{summary(fit)} \tab table of HRs with confidence intervals and p-values,
#'     \code{Reading:} lines, likelihood ratio test, AIC; \code{summary} adds the null likelihood and
#'     guidance \cr
#'   \code{\link{estimates}(fit)} \tab the same table as a data frame (for reports) \cr
#'   \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC}, \code{nobs}
#'     \tab the usual extractors (log-scale coefficients) \cr
#'   \code{predict(fit, newdata, times, type)} \tab \code{"lp"}: linear predictor;
#'     \code{"survival"}: survival probabilities at \code{times} \cr
#'   \code{plot(fit, newdata)} \tab predicted survival curves; without \code{newdata}, the average
#'     curve over the subjects of the data; \code{legend}, \code{labels}, \code{col}, \code{lty}, \code{lwd}; every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
#'   \code{residuals(fit, type)} \tab martingale, deviance, Cox-Snell, Schoenfeld, scaled Schoenfeld
#'     (see \code{\link{residuals.SurvX}}) \cr
#'   \code{\link{ph_test}(fit)} \tab test of proportional hazards \cr
#'   \code{\link{tt_effect}(fit, times)} \tab models with \code{tt()}: HR at chosen times \cr
#'   \code{\link{compare_models}}, \code{\link{brier_score}} \tab
#'     predictive performance \cr
#' }
#' @references
#' \emph{Model and partial likelihood:}
#' Cox DR (1972). Regression models and life-tables. Journal of the Royal Statistical Society,
#'   Series B 34:187-220.
#'
#' \emph{Tied event times:}
#' Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.
#' Efron B (1977). The efficiency of Cox's likelihood function for censored data. Journal of the
#'   American Statistical Association 72:557-565.
#'
#' \emph{Baseline hazard:}
#' Breslow NE (1972). Discussion of the paper by D. R. Cox. Journal of the Royal Statistical
#'   Society, Series B 34:216-217.
#'
#' \emph{Delayed entry and time-varying covariates (counting-process form):}
#' Andersen PK, Gill RD (1982). Cox's regression model for counting processes: a large sample study.
#'   Annals of Statistics 10:1100-1120.
#'
#' \emph{Strata:}
#' Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed. Wiley,
#'   Section 4.4.
#'
#' \emph{Robust variance:}
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
#'   the American Statistical Association 84:1074-1078.
#'
#' \emph{Likelihood ratio test and AIC in the print:}
#' Wilks SS (1938). The large-sample distribution of the likelihood ratio for testing composite
#'   hypotheses. Annals of Mathematical Statistics 9:60-62.
#' Akaike H (1974). A new look at the statistical model identification. IEEE Transactions on
#'   Automatic Control 19:716-723.
#'
#' \emph{Residuals and model checking:}
#' Therneau TM, Grambsch PM, Fleming TR (1990). Martingale-based residuals for survival models.
#'   Biometrika 77:147-160.
#' Grambsch PM, Therneau TM (1994). Proportional hazards tests and diagnostics based on weighted
#'   residuals. Biometrika 81:515-526.
#' Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer,
#'   Chapters 3, 6 and 7.
#'
#' The references of the methods used in a particular fit: \code{sx_references(fit)}; all
#' references behind \code{cox()}: \code{sx_references("cox")}.
#' @seealso
#' \code{\link{Event}} for the outcome; \code{\link{ph_test}}, \code{\link{residuals.SurvX}} for
#' model checking; \code{\link{predict.SurvX}}; \code{\link{csc}} and \code{\link{fg}} for competing
#' risks; \code{\link{parsurv}} for parametric models; \code{\link{sx_references}}.
#' @examples
#' set.seed(3)
#' n <- 300
#' d <- data.frame(treat = factor(rbinom(n, 1, 0.5), labels = c("control", "new")),
#'                 age = round(rnorm(n, 60, 10)),
#'                 centre = sample(c("A", "B", "C"), n, TRUE))
#' rate <- 0.1 * exp(-0.4 * (d$treat == "new") + 0.03 * (d$age - 60)) *
#'   c(A = 1, B = 2, C = 0.5)[d$centre]
#' t <- rexp(n, rate); cens <- runif(n, 0, 15)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#'
#' ## 1. fit and read the hazard ratios (age per 10 years)
#' fit <- cox(Event(time, status) ~ treat + I(age / 10) + strata(centre), d)
#' fit
#' estimates(fit)                     # the table as a data frame
#'
#' ## 2. check proportional hazards
#' ph_test(fit)
#'
#' ## 3. absolute risks: survival at 5 and 10 years for two patients of centre A
#' nd <- data.frame(treat = c("control", "new"), age = 60, centre = "A")
#' predict(fit, nd, times = c(5, 10), type = "survival")
#' plot(fit, nd, labels = c("control", "new"))
#'
#' ## 4. delayed entry: subjects observed from 'entry' on
#' d$entry <- runif(n, 0, 0.3) * d$time
#' cox(Event(time, status, entry = entry) ~ treat + I(age / 10), d)
#'
#' ## 5. correlated rows: robust standard errors (two rows per family here)
#' d$family <- rep(seq_len(n / 2), each = 2)
#' cox(Event(time, status) ~ treat + I(age / 10) + cluster(family), d)
#'
#' ## 6. an effect that changes over time: tt()
#' d$new <- as.numeric(d$treat == "new")
#' ft <- cox(Event(time, status) ~ new + tt(new) + I(age / 10) + strata(centre), d,
#'           tt = function(t) log(t))
#' ft                                     # HR of the new treatment at the quartiles of time
#' tt_effect(ft, times = c(1, 5, 10))
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
cox <- function(formula, data, ties = c("efron", "breslow"), weights = NULL, robust = FALSE, max_iter = 50L, tol = 1e-10,
                tt = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); ties <- match.arg(ties)
  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "cox()", specials_ok = TRUE, tt_ok = TRUE, frailty_ok = TRUE, offset_ok = TRUE, by_rows = TRUE)
  if (any(f$status > 1L)) stop("cox() needs a 0/1 status; use csc() for cause-specific Cox models", call. = FALSE)
  if (!is.null(f$frailty)) {
    if (!is.null(weights)) stop("frailty() cannot be combined with weights", call. = FALSE)
    if (isTRUE(robust)) stop("frailty() models the dependence within clusters; robust = TRUE is not needed", call. = FALSE)
    return(.cox_frailty(cl, f, max(max_iter, 100L), tol))
  }
  n <- length(f$time); p <- ncol(f$X)
  if (p < 1L && is.null(f$offset)) stop("at least one covariate or an offset() is needed", call. = FALSE)
  if (!is.null(weights)) {
    omit <- attr(f$mf, "na.action")
    if (!is.null(omit)) weights <- weights[-omit]
    if (length(weights) != n) stop("weights must have one value per row of data", call. = FALSE)
    if (!is.numeric(weights)) stop("weights must be numeric", call. = FALSE)
    if (!all(is.finite(weights) & weights >= 0)) stop("weights must be finite and not negative", call. = FALSE)
    if (!any(weights > 0)) stop("all weights are zero", call. = FALSE)
  }
  robust <- isTRUE(robust) || !is.null(f$cluster)
  if (length(f$tt_cols)) {
    if (is.null(tt)) stop("the formula has tt() terms: give the function of time, for example tt = function(t) log(t)", call. = FALSE)
    s <- .tt_split(f, weights, tt)
    r <- .cox_fit(s$time, s$status, s$X, s$weights, ties, max_iter, tol, s$entry, s$strata, s$offset)
    vm <- r$vcov
    if (robust) r$vcov <- .cox_robust(r, s$time, s$status, s$X, s$weights, ties, s$entry, s$strata, s$cluster, s$offset)
  } else {
    r <- .cox_fit(f$time, f$status, f$X, weights, ties, max_iter, tol, f$entry, f$strata, f$offset, f$X_rows)
    f$X_rows <- NULL
    vm <- r$vcov
    if (robust) r$vcov <- .cox_robust(r, f$time, f$status, f$X, weights, ties, f$entry, f$strata, f$cluster, f$offset)
  }
  CoxFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
         coefficients = r$coefficients, vcov = r$vcov, loglik = r$loglik, n = n, nevent = r$nevent,
         iterations = r$iterations, converged = r$converged, flags = r$flags,
         time = f$time, status = f$status, X = f$X, ties = ties, weights = weights, offset = f$offset, offset_terms = f$offset_terms,
         loglik_null = r$loglik_null,
         entry = f$entry, strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars,
         cluster = f$cluster, robust = robust, vcov_model = vm,
         tt = if (length(f$tt_cols)) list(fun = tt, cols = f$tt_cols) else NULL)
}

# Time-varying coefficients: every row is split at the event times inside its (entry, time]
# interval, and the tt() columns become x * g(t) evaluated at the end of each piece. The pieces
# contain exactly one event time each (their end), so the partial likelihood of the split data is
# that of the model log h(t | x) = log h0(t) + beta'x + gamma x g(t), as in survival::coxph(tt = ).
.tt_split <- function(f, weights, tt) {
  time <- f$time; status <- f$status; n <- length(time)
  entry <- f$entry %||% rep(0, n)
  et <- sort(unique(time[status == 1L]))
  N <- .te_split_size(entry, time, et)                # rows after cutting at the event times strictly inside (entry, time]
  if (N > 5e7) stop("tt(): splitting at every event time would create ", format(N, big.mark = ","),
                    " rows; use fewer distinct times (round them) or split follow-up into periods yourself", call. = FALSE)
  sp <- .te_split(entry, time, status, et)            # C++ core
  idx <- sp$idx; stop_t <- sp$stop; start_t <- sp$start
  X <- f$X[idx, , drop = FALSE]
  funs <- if (is.function(tt)) rep(list(tt), length(f$tt_cols)) else tt
  if (!is.list(funs) || length(funs) != length(f$tt_cols) || !all(vapply(funs, is.function, logical(1))))
    stop("tt must be a function of time, or a list with one function per tt() term", call. = FALSE)
  for (j in seq_along(f$tt_cols)) {
    a <- formals(funs[[j]])                    # arguments without a default, "..." aside: only the time can be one of them
    if (sum(vapply(a[names(a) != "..."], function(v) is.symbol(v) && !nzchar(as.character(v)), logical(1))) > 1L)
      stop("tt must be a function of the time only, function(t): the term tt(x) is x multiplied by tt(time)", call. = FALSE)
    g <- funs[[j]](stop_t)
    if (length(g) != length(stop_t) || any(!is.finite(g)))
      stop("tt function ", j, " must return a finite value for every time (log(t) needs t > 0)", call. = FALSE)
    X[, f$tt_cols[j]] <- .sx_ew("mul", X[, f$tt_cols[j]], g)
  }
  c(list(time = stop_t, status = sp$status, X = X, entry = start_t,
         weights = if (is.null(weights)) NULL else weights[idx],
         strata = if (is.null(f$strata)) NULL else f$strata[idx],
         cluster = if (!is.null(f$cluster)) f$cluster[idx] else idx),
    if (!is.null(f$offset)) list(offset = f$offset[idx]))
}

# arguments shared by the C routines of the extended Cox model
.cox_args <- function(time, status, X, weights, entry, strata, offset = NULL, X_rows = NULL) {
  n <- length(time)
  list(as.integer(n), as.integer(ncol(X)), as.integer(!is.null(entry)), if (is.null(entry)) double(n) else as.double(entry),
       as.double(time), as.integer(status), as.integer(!is.null(strata)), if (is.null(strata)) integer(n) else as.integer(strata),
       if (is.null(X_rows)) .rm(X) else X_rows, as.integer(!is.null(weights)), if (is.null(weights)) double(n) else as.double(weights),
       as.integer(!is.null(offset)), if (is.null(offset)) double(n) else as.double(offset))
}

.cox_fit <- function(time, status, X, weights, ties, max_iter = 50L, tol = 1e-10, entry = NULL, strata = NULL, offset = NULL, X_rows = NULL) {
  p <- ncol(X)
  r <- do.call(.C, c(list(SX_cox2), .cox_args(time, status, X, weights, entry, strata, offset, X_rows),
                     list(as.integer(ties == "efron"), as.integer(max_iter), as.double(tol),
                          beta = double(p), var = double(p * p), info_d = double(3), info_i = integer(4), rc = integer(1),
                          NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "cox")
  nm <- colnames(X)
  list(coefficients = stats::setNames(r$beta, nm), vcov = matrix(r$var, p, p, dimnames = list(nm, nm)),
       loglik = r$info_d[2L], loglik_null = r$info_d[1L], nevent = r$info_i[4L], iterations = r$info_i[1L],
       converged = as.logical(r$info_i[2L]), flags = r$info_i[3L])
}

# score residuals (n x p), Efron or Breslow form; their sum is the score
.cox_score <- function(beta, time, status, X, weights, ties, entry, strata, offset = NULL) {
  n <- length(time); p <- ncol(X)
  r <- do.call(.C, c(list(SX_cox_score), .cox_args(time, status, X, weights, entry, strata, offset),
                     list(as.integer(ties == "efron"), as.double(beta), U = double(n * p), rc = integer(1),
                          NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "score residuals")
  matrix(r$U, n, p, byrow = TRUE, dimnames = list(NULL, colnames(X)))
}

# robust variance of Lin & Wei (1989): V (sum_c U_c U_c') V, with U_c the score residuals summed
# within cluster c (each row its own cluster without cluster())
.cox_robust <- function(fit, time, status, X, weights, ties, entry, strata, cluster, offset = NULL) {
  U <- .cox_score(fit$coefficients, time, status, X, weights, ties, entry, strata, offset)
  V <- fit$vcov
  if (!all(is.finite(V))) return(V)
  n <- nrow(U); p <- ncol(U)
  cl <- if (is.null(cluster)) integer(1) else match(cluster, unique(cluster)) - 1L
  r <- .C(SX_sandwich, as.integer(n), as.integer(p), .rm(U), as.integer(!is.null(cluster)), as.integer(cl),
          as.integer(if (is.null(cluster)) 0L else max(cl) + 1L), .rm(V), out = double(p * p), rc = integer(1), PACKAGE = "SurvX")
  .sx_rc(r$rc, "robust variance")
  .matrix_rm(r$out, p, p, dimnames(V))
}

# Breslow/Efron baseline cumulative hazard, per stratum (column stratum: 0-based code)
.cox_baseline_raw <- function(beta, time, status, X, weights, ties, entry, strata, offset = NULL) {
  n <- length(time)
  r <- do.call(.C, c(list(SX_cox2_baseline), .cox_args(time, status, X, weights, entry, strata, offset),
                     list(as.integer(ties == "efron"), as.double(beta), time = double(n), cumhaz = double(n),
                          stratum = integer(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "baseline hazard")
  k <- seq_len(r$m)
  data.frame(time = r$time[k], cumhaz = r$cumhaz[k], stratum = r$stratum[k])
}

.cox_baseline <- function(object, X = object@X) {
  .cox_baseline_raw(object@coefficients, object@time, object@status, X, object@weights, object@ties,
                    object@entry, object@strata, object@offset)
}

# cumulative hazard of baseline bh at times tt for rows in strata s (0-based; NULL: one stratum)
.cumhaz_at <- function(bh, tt, s = NULL) {
  if (is.null(s)) return(.step_at(bh$time, bh$cumhaz, tt, 0))
  out <- numeric(length(tt))
  for (k in unique(s)) {
    i <- s == k; b <- bh[bh$stratum == k, , drop = FALSE]
    out[i] <- if (nrow(b)) .step_at(b$time, b$cumhaz, tt[i], 0) else 0
  }
  out
}

#' Predictions from SurvX models
#'
#' @description
#' Predictions from every fitted model of SurvX: linear predictors, survival probabilities,
#' cumulative incidences, hazards, quantiles (median time), restricted mean survival time and cured
#' fractions, for new subjects or for the subjects of the data, optionally with standard errors and
#' confidence limits. Absolute predictions such as these are usually the clearest way to report a
#' model: "a 60-year-old patient on the new treatment has a 24\% risk of relapse within 5 years".
#'
#' \strong{Use it when} a fitted model is to be turned into absolute risks, survival probabilities,
#' times or linear predictors for chosen covariate profiles or for the subjects of a data set.
#'
#' \strong{Use something else when} curves with bootstrap intervals over a grid of times are wanted
#' (\code{\link{cif_data}}, \code{\link{cif_plot}}); standardised risks under interventions with
#' their standard errors (\code{\link{adjusted_risk}}); the hazard ratio of a time-varying effect
#' (\code{\link{tt_effect}}); or the predictive accuracy of the model (\code{\link{assess}}).
#' @details
#' Cox models: \eqn{S(t \mid x) = \exp\{-\hat H_0(t) e^{x'\hat\beta}\}} with the Breslow
#' estimate of the baseline cumulative hazard. Cause-specific Cox models: the cumulative incidence
#' \eqn{\int_0^t \hat S(u-)\, d\hat H_k(u \mid x)} from all cause-specific hazards (product-limit
#' or exponential form of \eqn{\hat S}, see \code{product_limit} of \code{\link{csc}}). Fine-Gray
#' models: \eqn{1 - \exp\{-\hat\Lambda_{10}(t) e^{x'\hat\beta}\}}. Direct and parametric models
#' evaluate the fitted distribution; parametric cause-specific models integrate the hazards
#' numerically (Gauss-Legendre). Standard errors of direct and parametric predictions use the delta
#' method with the covariance matrix of the parameters; limits are computed on a transformed scale
#' (log-log for probabilities, log for hazards and times) and transformed back.
#' @section Usage:
#' \code{predict(object, newdata = NULL, times, type, cause = 1, se = FALSE, level = 0.95,
#' average = FALSE, p = 0.5, threads = 2)}; each model class accepts the arguments that apply to it.
#' @section Arguments:
#' \describe{
#' \item{\code{object}}{a fitted model.}
#' \item{\code{newdata}}{a data frame with one row per subject to predict for, containing every
#'   covariate of the model (and the \code{strata()} variables of a stratified Cox or parametric model, the
#'   variables of its \code{offset()} terms and of the \code{anc} formulas of \code{parsurv}). Factors may
#'   be given as character values of their levels. \code{NULL}: the subjects used for fitting.}
#' \item{\code{times}}{time points. For \code{directcif} fits \code{Inf} gives the plateau; for
#'   \code{parsurv} with \code{type = "rmst"} and \code{directcif} with \code{type = "rmtl"} the upper limits of
#'   integration (finite, non-negative, in any order). \code{parsurv} with \code{type = "quantile"} or \code{"mean"} and
#'   \code{cure} with \code{type = "cured"} do not depend on time: giving \code{times} with them is an error.}
#' \item{\code{type}}{for \code{cox}: \code{"lp"} (linear predictor, the default without \code{times}) or
#'   \code{"survival"} (the default when \code{times} are given; \code{times} with \code{"lp"} is an error). For
#'   \code{parsurv}: \code{"survival"}, \code{"hazard"}, \code{"cumhaz"}, \code{"quantile"} (at the
#'   probabilities \code{p}), \code{"rmst"} (restricted mean survival time up to \code{times}) or
#'   \code{"mean"} (mean survival time, the restricted mean at infinity, without \code{times}; \code{Inf}
#'   where the distribution has an infinite mean or a fraction that never fails). For \code{csc} with a
#'   parametric baseline: \code{"cif"} or \code{"survival"} (event-free probability). For
#'   \code{cure}: \code{"survival"}, \code{"hazard"}, \code{"cumhaz"}, \code{"uncured"} (survival
#'   of the uncured) or \code{"cured"} (the cured fraction, without \code{times}). For \code{directcif}:
#'   \code{"cif"} (default) or \code{"rmtl"}, the restricted mean time lost to the cause up to each of
#'   \code{times}, \eqn{\int_0^\tau F_k(t \mid z)\,dt}, from the fitted parametric incidence.}
#' \item{\code{p}}{\code{parsurv}, \code{type = "quantile"}: probabilities; the time by which a
#'   fraction \code{p} has failed (\code{p = 0.5}: the median). Giving \code{p} with another type is an error.}
#' \item{\code{cause}}{cause of interest (\code{csc} and \code{directcif} fits).}
#' \item{\code{se}}{for \code{directcif}, \code{parsurv} and parametric \code{csc} fits: also return
#'   delta-method standard errors (and, for \code{parsurv} and parametric \code{csc}, pointwise
#'   limits: complementary log-log scale for probabilities, log scale for positive quantities).}
#' \item{\code{level}}{confidence level of the limits.}
#' \item{\code{average}}{\code{parsurv} and parametric \code{csc}: the average over the rows of
#'   \code{newdata} (marginal curve), with its standard error.}
#' \item{\code{threads}}{parametric \code{csc} fits: number of threads on which the rows of \code{newdata} are computed
#'   (default 2); the results do not depend on it. These predictions integrate the hazards numerically for every row, so
#'   with many rows, standard errors or a repeated use (bootstrap) a larger number shortens the run.}
#' \item{\code{...}}{not used.}
#' }
#' @section Choosing what to predict:
#' \itemize{
#'   \item For one event type: survival probabilities at clinically meaningful times
#'     (\code{type = "survival"}), the median time (\code{parsurv}, \code{type = "quantile"}) or
#'     the restricted mean (\code{type = "rmst"}); the mean survival time (\code{parsurv},
#'     \code{type = "mean"}) only where the extrapolation of the distribution beyond follow-up is
#'     credible, since the mean depends on the whole tail of the distribution.
#'   \item With competing risks: the cumulative incidence of the cause of interest, from
#'     \code{fg}, \code{csc} or \code{directcif}; \code{csc} gives incidences of all causes that
#'     add up correctly with the event-free probability. The restricted mean time lost to a cause
#'     (\code{directcif}, \code{type = "rmtl"}) summarises the whole incidence curve up to a horizon in units of
#'     time: an RMTL of 1.2 years at \eqn{\tau = 5} means that, of the first 5 years, 1.2 are lost on average to
#'     that cause (Conner and Trinquart 2021); \code{\link{rmtl}} gives the non-parametric version by group.
#'   \item \emph{Individual} predictions (one row of \code{newdata} per profile) describe typical
#'     patients; \emph{marginal} predictions (the average over the subjects of a population,
#'     \code{average = TRUE}, or \code{\link{cif_data}} with \code{type = "marginal"}) give
#'     standardised, population-level risks, for example to compare treatments as if everybody had
#'     received each.
#'   \item Cox and Fine-Gray baselines are step functions and are not defined beyond the last
#'     event time; parametric models give smooth curves and can extrapolate, with the caveat that the
#'     extrapolation rests on the distribution only.
#' }
#' @section Interpreting the result:
#' Each entry is the prediction for one row of \code{newdata} (rows) at one time (columns named
#' \code{t=...}). A survival probability of 0.80 at \code{t = 5} means that 80\% of subjects with that
#' covariate profile are expected to be event-free at time 5; a cumulative incidence of 0.24 means that
#' 24\% are expected to have had the event of the cause of interest by then, with competing events
#' taken into account. A linear predictor is on the log-hazard scale relative to the reference
#' profile (all covariates zero, first factor levels): it ranks subjects but is not a risk. Limits from
#' \code{se = TRUE} are pointwise: each holds at its own time, not for the whole curve. A prediction
#' for a profile far outside the data (an age of 95 in a study of adults under 70) is an extrapolation
#' of the model and should not be reported as data-based.
#' @section Messages and common problems:
#' \itemize{
#'   \item "times are needed for type = "survival"": a probability needs time points.
#'   \item "times is not used with type = "quantile"" (or \code{"mean"} of \code{parsurv}, \code{"cured"} of
#'     \code{cure}): these quantities do not depend on time, so \code{times} is refused instead of being ignored.
#'     For a quantile give the probability in \code{p}; for the mean and the cured fraction give neither.
#'   \item "p is used only with type = "quantile"": \code{p} is the probability of a quantile and has no meaning
#'     for another type; use \code{times} there.
#'   \item "times must be given (p for type = "quantile")": every type except \code{"mean"} needs the time
#'     points (or the probabilities) it is evaluated at.
#'   \item "newdata must contain the variables of ... (the model has an offset)" and "newdata does not
#'     have the strata variable(s)": \code{newdata} lacks a column that the model uses.
#'   \item "newdata has strata that are not in the data": a stratified model has no baseline for a
#'     stratum it was not fitted to.
#'   \item "times (the horizons tau) must be given for type = "rmtl"" and "... must be finite and
#'     non-negative ...": the restricted mean time lost needs finite upper limits.
#'   \item "type = "rmtl" is not available for fg() fits" (and for \code{csc()} with a Cox baseline and
#'     \code{time_effects()}): these predictions are cumulative incidences; use a \code{directcif} fit or the
#'     non-parametric \code{\link{rmtl}}.
#'   \item "newdata does not have the variable(s) of anc": a \code{parsurv} model with covariates of the
#'     shape parameters needs them in \code{newdata}.
#'   \item "... is not available for a model with time-varying coefficients (tt())": the effect of a
#'     \code{tt()} term depends on time; \code{\link{tt_effect}} reports it at chosen times.
#'   \item "newdata does not have the variable(s) of the model: 'x'" names the missing columns. Every variable
#'     of the model that was a column of the data of the fit must be a column of \code{newdata}; a variable of the
#'     same name in the workspace is not used. Other names in the formula, such as the constant \code{k} of
#'     \code{I(age - k)}, are read where the formula was written, and "newdata has ... row(s) but ..." says that
#'     such a variable has another length than \code{newdata};
#'     "newdata: factor ... has new level ..." names a level that the fit did not see.
#'   \item A missing covariate in \code{newdata} gives a missing prediction. The figures (\code{plot()}, \code{autoplot()}) and
#'     \code{\link{cif_data}} stop with "newdata has missing values in row(s) ...", because a curve needs every covariate.
#'   \item "the prediction cannot be computed: the covariates are far from 0" (models with \code{frailty()} terms): the baseline
#'     hazard refers to covariate values of 0; use \code{I(year - 2000)}, say, in the formula and fit again. The predictions of the
#'     other models do not depend on the origin of a covariate.
#' }
#' @section Works with:
#' Fits of \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{directcif}},
#' \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{cifreg_binom}}, \code{\link{pseudo_glm}},
#' models with \code{\link{frailty}} terms (marginal over the frailty by default; see that page),
#' \code{\link{landmark}} fits (one table per landmark), \code{\link{time_effects}},
#' \code{\link{turnbull}}, and the curves of \code{\link{km}} and \code{\link{aj}}. The evaluators (\code{\link{assess}}, \code{\link{brier_score}},
#' \code{\link{cindex}}) call it internally, and \code{\link{adjusted_risk}} and
#' \code{\link{cif_data}} average it over a population. Models with \code{tt()} terms are refused for
#' survival predictions (see above).
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}): Cox predictions agree with \code{survival::survfit.coxph}, Fine-Gray
#' predictions with \code{cmprsk::predict.crr} (\eqn{2 \times 10^{-8}}), cause-specific predictions
#' with \code{riskRegression::CSC} (\eqn{4 \times 10^{-7}}), and parametric predictions with
#' \code{flexsurv} within the tolerance of its optimiser. In a Monte Carlo study the 95\% intervals of
#' parametric survival predictions covered 93.5 to 94.9\%. The mean survival time of \code{parsurv}
#' agrees with its closed form (exponential, Weibull, log-normal, log-logistic) to \eqn{10^{-13}}
#' and with the numerical integral of the fitted survival function (other distributions) to
#' \eqn{10^{-9}}; its delta-method standard error agrees with a numerical gradient to \eqn{10^{-9}}.
#' The restricted mean time lost of \code{directcif} (joint, weighted and constrained fits, every baseline,
#' link and modifier) agrees with \code{stats::integrate()} of the predicted incidence to \eqn{4 \times 10^{-15}}
#' and its standard error with a numerical delta method to \eqn{3 \times 10^{-9}} (relative); in data drawn from
#' the model (\eqn{n} = 2000 and 20000) it lies within 1.7 standard errors of the true value and close to the
#' non-parametric \code{\link{rmtl}}.
#' @return
#' a matrix with one row per row of \code{newdata} and one column per time point
#'   (a vector for \code{type = "lp"}); with \code{se = TRUE} a list with \code{cif} and \code{se}
#'   (\code{directcif}; \code{rmtl} and \code{se} with \code{type = "rmtl"}, columns named \code{tau=...}) or \code{est}, \code{se}, \code{lower} and \code{upper} (\code{parsurv},
#'   parametric \code{csc}).
#' @references
#' Breslow NE (1974) Covariance analysis of censored survival data. Biometrics 30:89-99.
#'
#' Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978) The analysis
#'   of failure times in the presence of competing risks. Biometrics 34:541-554.
#'
#' Benichou J, Gail MH (1990) Estimates of absolute cause-specific risk in cohort studies. Biometrics
#'   46:813-826.
#'
#' Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
#'   Journal of the American Statistical Association 94:496-509.
#'
#' Kalbfleisch JD, Prentice RL (2002) The Statistical Analysis of Failure Time Data, 2nd ed. Wiley.
#'
#' Hinchliffe SR, Lambert PC (2013) Flexible parametric modelling of cause-specific hazards to
#'   estimate cumulative incidence functions. BMC Medical Research Methodology 13:13.
#'
#' Casella G, Berger RL (2002) Statistical Inference, 2nd ed. Duxbury, Section 5.5 (delta method).
#'
#' Collett D (2015) Modelling Survival Data in Medical Research, 3rd ed. Chapman and Hall/CRC,
#'   Section 5.1 (mean survival time).
#'
#' Jeong J-H, Fine JP (2007) Parametric regression on cumulative incidence function. Biostatistics
#'   8:184-196, eq. (5.1) (delta method for the direct models).
#'
#' Conner SC, Trinquart L (2021) Estimation and modeling of the restricted mean time lost in the
#'   presence of competing risks. Statistics in Medicine 40:2177-2196.
#'
#' The same list, with the sources of every function of the package: \code{sx_references("predict")}.
#' @seealso
#' \code{\link{cif_data}} and \code{\link{cif_plot}} (curves with bootstrap intervals),
#' \code{\link{hazard_plot}}, \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
#' \code{\link{parsurv}}, \code{\link{directcif}}, \code{\link{cure}}.
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(treat = rbinom(n, 1, 0.5), age = round(rnorm(n, 60, 10)))
#' t <- rweibull(n, 1.4, 5 * exp(0.4 * d$treat - 0.02 * (d$age - 60))); cens <- runif(n, 0, 10)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#' nd <- data.frame(treat = 0:1, age = 60)
#'
#' ## Cox: survival at 2 and 5 years for two profiles
#' fc <- cox(Event(time, status) ~ treat + age, d)
#' predict(fc, nd, times = c(2, 5), type = "survival")
#'
#' ## Weibull: survival with limits, median time, restricted mean up to 5 years
#' fw <- parsurv(Event(time, status) ~ treat + age, d)
#' predict(fw, nd, times = c(2, 5), se = TRUE)
#' predict(fw, nd, type = "quantile", p = 0.5)
#' predict(fw, nd, times = 5, type = "rmst")
#' predict(fw, nd, type = "mean")                 # mean survival time (extrapolated)
#'
#' ## marginal (standardised) survival: everybody treated versus nobody treated
#' d1 <- transform(d, treat = 1); d0 <- transform(d, treat = 0)
#' c(treated = predict(fw, d1, times = 5, average = TRUE),
#'   untreated = predict(fw, d0, times = 5, average = TRUE))
#'
#' ## competing risks: restricted mean time lost to cause 1 up to 2 and 4 (direct model)
#' d$cause <- ifelse(d$status == 1, ifelse(runif(n) < 0.6, 1L, 2L), 0L)
#' fd <- directcif(Event(time, cause) ~ treat, d)
#' predict(fd, nd, times = c(2, 4), cause = 1, type = "rmtl", se = TRUE)
#' @name predict.SurvX
NULL

S7::method(predict, CoxFit) <- function(object, newdata = NULL, times = NULL, type = c("lp", "survival"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "cox()", "single")
  .no_tt(object, "predict()")
  ## times without a type ask for survival at those times; the linear predictor has no time
  type <- if (missing(type) && !is.null(times)) "survival" else match.arg(type)
  if (type == "lp" && !is.null(times))
    stop("predict() of a cox() fit: type = \"lp\", the linear predictor, does not depend on time; omit times, or use type = \"survival\"", call. = FALSE)
  Xn <- .sx_newX(object, newdata)
  on <- .sx_newoffset(object, newdata)                 # NULL without an offset(); an error if newdata lacks its variables (P1)
  if (type == "lp") return(.sx_linpred(Xn, object@coefficients, on))
  if (is.null(times)) stop("times are needed for type = \"survival\"", call. = FALSE)
  at <- .sx_centred(object@X, object@coefficients, Xn); Xn <- at$Xn
  bh <- .cox_baseline(object, at$X)
  sn <- .sx_newstrata(object, newdata)
  H <- if (is.null(sn)) .step_at(bh$time, bh$cumhaz, times, 0)
       else t(vapply(seq_len(nrow(Xn)), function(i) .cumhaz_at(bh, times, rep(sn[i], length(times))), numeric(length(times))))
  if (!is.null(sn) && length(times) == 1L) H <- matrix(H, ncol = 1L)
  out <- .sx_ph_predict(Xn, object@coefficients, H, "survival", offset = on)
  dimnames(out) <- list(NULL, paste0("t=", times))
  out
}

#' Hazard ratio at chosen times for time-varying coefficients
#'
#' @description
#' For a Cox model with \code{tt()} terms (see \code{\link{cox}}), the hazard ratio of each such
#' covariate at the requested times, \eqn{\exp\{\beta + \gamma\, g(t)\}}, with a Wald confidence
#' interval. It turns the two coefficients of a time-varying effect into the quantity to report:
#' "the hazard ratio of treatment was 0.55 at 6 months and 0.85 at 3 years".
#'
#' \strong{Use it when} a Cox model has a time-varying coefficient (a \code{tt()} term, usually
#' added because \code{\link{ph_test}} rejected proportional hazards) and the effect is to be reported
#' at chosen times.
#'
#' \strong{Use something else when} the change of the effect over time is to be estimated without
#' choosing a function of time: \code{\link{time_effects}} (piecewise effects), or
#' \code{\link{landmark}} for effects among those still at risk at later times.
#' @param fit a model fitted by \code{\link{cox}} with \code{tt()} terms.
#' @param times the times (positive) at which the effect is wanted; default the quartiles of the event times.
#' @param level confidence level.
#' @details
#' For a covariate \eqn{x} entered as \code{x + tt(x)} with \code{tt = g}, the log hazard ratio at
#' time \eqn{t} is \eqn{\beta + \gamma g(t)} with variance
#' \eqn{V_{\beta\beta} + g(t)^2 V_{\gamma\gamma} + 2 g(t) V_{\beta\gamma}}. When \code{x} itself is not
#' in the model, \eqn{\beta = 0}.
#' @section Interpreting the result:
#' Each row gives the hazard ratio of one unit of the covariate (or of a factor level against the
#' reference) at one time, among subjects still at risk at that time. \code{hr = 0.55} at
#' \code{time = 0.5} means that, at that moment, the hazard of subjects with the covariate is 45\%
#' lower. A hazard ratio that moves towards 1 over time is a fading effect; one that crosses 1 is an
#' effect that reverses. The limits are pointwise (one time at a time). The shape of the change is
#' the one imposed by the chosen function \eqn{g}; times outside the range of the event times
#' extrapolate that function.
#' @section Messages and common problems:
#' "fit must be a cox() model with tt() terms": the function only applies to such fits; for a model
#' without \code{tt()}, the hazard ratio is constant and is in \code{estimates(fit)}.
#' @section Works with:
#' Fits of \code{\link{cox}} with \code{tt()} terms, including strata, weights, clusters (robust
#' variance) and delayed entry, since it uses only the coefficients and their covariance matrix.
#' \code{\link{estimates}}, \code{summary} and \code{coef} give the raw coefficients
#' \eqn{\beta} and \eqn{\gamma}; \code{predict}, \code{\link{ph_test}} and \code{\link{cindex}} refuse
#' \code{tt()} models with a message that points to this function, and the other evaluators refuse them
#' with a message.
#' @return
#' A data frame with \code{term}, \code{time}, \code{g} (the value of the function of time),
#' \code{log_hr}, \code{se}, \code{hr}, \code{lower} and \code{upper}.
#' @references
#' Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer,
#'   Chapter 6.
#'
#' Cox DR (1972). Regression models and life-tables (with discussion). Journal of the Royal
#'   Statistical Society, Series B 34:187-220.
#'
#' Wald A (1943). Tests of statistical hypotheses concerning several parameters when the number of
#'   observations is large. Transactions of the American Mathematical Society 54:426-482.
#'
#' The same list, with the sources of every function of the package: \code{sx_references("tt_effect")}.
#' @seealso
#' \code{\link{cox}}, \code{\link{ph_test}}.
#' @examples
#' set.seed(4)
#' n <- 300
#' x <- rbinom(n, 1, 0.5)
#' t <- rweibull(n, ifelse(x == 1, 0.7, 1.5), 3); cens <- runif(n, 0, 6)
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x)
#' fit <- cox(Event(time, status) ~ x + tt(x), d, tt = function(t) log(t))
#' tt_effect(fit, times = c(0.5, 1, 2, 4))
#' @export
tt_effect <- function(fit, times = NULL, level = 0.95) {
  .sx_check_args()
  if (!S7::S7_inherits(fit, CoxFit) || is.null(fit@tt)) stop("fit must be a cox() model with tt() terms", call. = FALSE)
  if (is.null(times)) times <- .sx_quantile(fit@time[fit@status == 1L], c(0.25, 0.5, 0.75), type = 1L)
  if (any(times <= 0 | !is.finite(times))) stop("times must be positive, finite numbers: the functions of time in tt() are evaluated at event times, which are above zero", call. = FALSE)
  b <- fit@coefficients; V <- fit@vcov; nm <- names(b)
  funs <- if (is.function(fit@tt$fun)) rep(list(fit@tt$fun), length(fit@tt$cols)) else fit@tt$fun
  z <- .zq(level)
  out <- lapply(seq_along(fit@tt$cols), function(j) {
    jt <- fit@tt$cols[j]
    base <- sub("^tt\\((.*)\\)$", "\\1", nm[jt])
    jb <- match(base, nm)
    g <- funs[[j]](times); nt <- length(times)
    r <- .C(SX_te_effect, as.integer(nt), 1L, as.double(g), length(b), as.double(b), .rm(V),
            as.integer(c(if (is.na(jb)) -1L else jb - 1L, jt - 1L)), as.double(z), est = double(nt), se = double(nt), hr = double(nt),
            lower = double(nt), upper = double(nt), p = double(nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "tt() effect")
    data.frame(term = base, time = times, g = g, log_hr = r$est, se = r$se, hr = r$hr, lower = r$lower, upper = r$upper,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
