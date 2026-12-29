#' Time-varying effects: detect them, choose their form and refit the model
#'
#' @description
#' Checks whether the effect of each covariate of a Cox, cause-specific Cox or Fine-Gray model
#' changes over follow-up (a violation of proportional hazards), compares several forms for how it
#' changes, refits the model with the chosen forms and reports the hazard ratio as a function of
#' time, in a table, in plain words and in figures. With \code{report()} the whole analysis goes into
#' one HTML file with the methods and references.
#'
#' \strong{Use it when} \code{\link{ph_test}} has flagged a covariate, or as a routine check of a Cox
#' or Fine-Gray model whose hazard ratios you intend to report: it shows how the effect changes, not
#' only that it does.
#'
#' \strong{Use something else when} the form of the time-varying effect is known in advance (write it
#' in the formula with \code{tt()} in \code{\link{cox}} and read it with \code{\link{tt_effect}}), when
#' only a test of proportional hazards is wanted (\code{\link{ph_test}}), or when the model is
#' parametric, a direct cumulative incidence model or a frailty model (they are refused; see Works with).
#'
#' \strong{It assists; it does not decide for you.} The screening tests, the comparison of the forms
#' and the final model are reported separately so that each step can be checked; you can fix the form
#' of any covariate with \code{fix}. Intervals of a model chosen from the data do not account for the
#' choice unless \code{bootstrap} is used.
#' @param fit a model fitted by \code{\link{cox}} (without \code{tt()} terms), by \code{\link{csc}} with
#'   the Cox baseline, or by \code{\link{fg}}. Strata, delayed entry, (start, stop] rows, case weights
#'   and clusters of the fit are used.
#' @param forms the forms of the log hazard ratio \eqn{\beta(t)} to compare: a character vector of
#'   built-in forms, or a list that can also contain named functions of time (your own forms, see
#'   Details). \code{"constant"} is always included.
#' @param terms the terms of the model to examine (as in the formula, for example \code{"age"} or
#'   \code{"education"}); default all. The other terms keep a constant effect.
#' @param fix a named list (or named character vector) \code{term = form} that sets the form of a
#'   term instead of choosing it, for example \code{fix = list(treatment = "piecewise")}. Use it to
#'   fit a pre-specified model or for a sensitivity analysis.
#' @param screen which terms are given a chance of a time-varying form: \code{"holm"} (default)
#'   those whose test of a constant effect has a Holm-adjusted p-value below \code{alpha};
#'   \code{"unadjusted"} those with p below \code{alpha}; \code{"all"} every term (the choice then
#'   rests on \code{criterion} alone).
#' @param alpha level of the screening tests.
#' @param criterion how the form is chosen among the candidates of a term: \code{"aic"} (default) or
#'   \code{"bic"} (penalty \eqn{\log} of the number of events; favours simpler forms).
#' @param transform time scale of the screening test, as in \code{\link{ph_test}}: \code{"km"}
#'   (default; one minus the Kaplan-Meier estimate, for a Fine-Gray model one minus the weighted
#'   product-limit estimate of the subdistribution), \code{"rank"}, \code{"identity"} or \code{"log"}.
#' @param df degrees of freedom of the spline form.
#' @param breaks times at which a step in the effect is allowed (form \code{"piecewise"}). Default
#'   \code{NULL}: one change point chosen from the data (see Details).
#' @param times times at which the hazard ratios are reported. Default: the 10th, 25th, 50th, 75th
#'   and 90th percentiles of the event times (two significant digits).
#' @param level confidence level.
#' @param bootstrap number of bootstrap samples of the subjects (clusters, if the fit has them) in
#'   which the whole procedure (screening, choice of the forms, final fit) is repeated. \code{0}
#'   (default): none. 200 or more gives percentile intervals that include the choice of the forms
#'   and the frequency with which each form is chosen. At most 1000000.
#' @param seed seed of the bootstrap: a whole number, or \code{NULL} (default) to take the seed
#'   from the random numbers of the session (so that \code{set.seed()} before the call governs the
#'   result). With \code{rng = "R"} and a number the state of the session's generator is left as it
#'   was; with \code{rng = "core"} a whole number is required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @param max_rows (one number, 1 or larger; \code{Inf}: no limit) largest number of subjects at risk, summed over the event times (the rows of the data
#'   split at every event time), for which the forms change at every event time. Beyond it all forms but the steps change at up to 3200 quantiles of the event times, and the
#'   result says so.
#' @param threads number of threads on which the models of the forms are fitted (a whole number from 1 to 1024, default 2);
#'   the results do not depend on it. With many covariates and events more threads shorten the run: for a Fine-Gray model
#'   with 12 covariates, 1000 subjects and 424 events of the cause, 40 s on one thread, 21 s on two and 10 s on eight (one
#'   machine, 16 logical processors).
#' @details
#' \subsection{Model}{
#' For a covariate column \eqn{x} the log hazard ratio (cause-specific hazard ratio for \code{csc},
#' subdistribution hazard ratio for \code{fg}) is \eqn{\beta(t) = \beta + \gamma^\top B(t)}, with
#' \eqn{B} one of the forms:
#' \describe{
#'   \item{\code{"constant"}}{\eqn{B = 0}: proportional hazards.}
#'   \item{\code{"log"}}{\eqn{B(t) = \log(t / t_m)}, \eqn{t_m} the median event time, so that
#'     \eqn{e^\beta} is the hazard ratio at \eqn{t_m}. The commonest pattern: an effect that fades
#'     or builds up gradually.}
#'   \item{\code{"linear"}}{\eqn{B(t) = t - t_m}; not in the default set.}
#'   \item{\code{"piecewise"}}{\eqn{B(t) = I(t > \tau)}: one hazard ratio before \eqn{\tau} and one
#'     after. Without \code{breaks}, \eqn{\tau} is chosen by profile likelihood among the 20th to 80th
#'     percentiles (in steps of 10) of the event times and counted as one extra parameter in the
#'     criterion and in the likelihood ratio test, which is then approximate. With \code{breaks}, one
#'     step at every break.}
#'   \item{\code{"spline"}}{a natural cubic spline in \eqn{\log t} with \code{df} degrees of freedom,
#'     knots at quantiles of the log event times (Hess 1994; Gray 1992): any smooth pattern.}
#'   \item{your own}{a named function of time returning a vector, or a matrix with one column per
#'     basis function, for example \code{forms = list("constant", "log", sqrt = function(t) sqrt(t))}.}
#' }
#' A factor gets one time-varying term per level (each with the same form). Every model is fitted by
#' partial likelihood of the data split at every event time (which are not made), as \code{cox(..., tt = )} does
#' (Therneau and Grambsch 2000, Chapter 6), so the time functions are evaluated exactly at the event
#' times. For \code{fg} the same is done on the weighted counting-process data of Geskus (2011),
#' which reproduce the Fine-Gray estimator, with robust standard errors clustered on the subject
#' (Lin and Wei 1989). For a model fitted with \code{censoring = ~ ...} (and \code{truncation = ~ ...}) the rows
#' are those of the Fine-Gray estimator with the covariate-dependent weights (Cox models for the censoring time and for
#' the entry time, computed by the core); the standard errors of the final fit are the sandwich of the exact influence of every
#' case weight, which includes the estimation of the two Cox models (they equal those of \code{fg()} for constant effects), when the
#' model has no model strata and no censoring groups; otherwise the weights are treated as known
#' (a note says so). With a \code{truncation} model the weights \eqn{1/H} have a heavy tail and the standard errors, like those of
#' \code{fg()}, are too small (see \code{\link{fg}}); \code{bootstrap} is recommended in that case.
#' }
#' \subsection{Procedure}{
#' For each analysis (the Cox model, every cause of a cause-specific model, or the Fine-Gray model):
#' \enumerate{
#'   \item \strong{Screening.} The score test of Grambsch and Therneau (1994) of a constant effect,
#'     for every term (all its columns together) and globally; the same test as \code{\link{ph_test}} for Cox
#'     and cause-specific models. For the Fine-Gray model it is the score test of Zhou, Fine and Laird (2013), the test
#'     of \code{\link{ph_test}} for \code{fg}: its variance includes the estimation of the censoring (and entry)
#'     weights, and with delayed entry, case weights, strata, clusters, offset, censoring groups or censoring models it is
#'     the extension of that test described in \code{\link{ph_test}} (decision of 2026-12-03, ADR-025).
#'     Holm's (1979) adjustment controls the chance of flagging any term when all effects are
#'     constant.
#'   \item \strong{Comparison.} For every term in \code{terms}, each form is fitted with the other
#'     terms constant, and compared with the constant form by AIC (or BIC) and by the likelihood
#'     ratio test. For terms that passed the screening (or are in \code{fix}), the form with the
#'     smallest criterion is chosen; for the others the effect stays constant. A term can pass the
#'     screening and still keep the constant form when no form improves the criterion.
#'   \item \strong{Final model.} All chosen forms are fitted together. If that model does not converge,
#'     the term whose form gains least is made constant and the model refitted (reported in a note).
#'   \item \strong{Effects.} \eqn{e^{\beta(t)}} with a Wald interval at \code{times}, and a curve over
#'     follow-up for the figures.
#'   \item \strong{Bootstrap} (optional). Steps 1 to 4 in every bootstrap sample.
#' }
#' }
#' \subsection{Combining with the rest of the package}{
#' \code{predict()} gives survival (\code{cox}) or cumulative incidence (\code{fg}; \code{csc}, from
#' the cause-specific hazards with product-limit overall survival) with the time-varying effects;
#' these predictions can be compared with other models through \code{\link{brier_score}} or
#' \code{\link{compare_models}} with a function that calls \code{time_effects()}.
#' \code{\link{sx_references}(x)} lists the methods used. A form found here can be refitted as an
#' ordinary model: \code{cox(Event(time, status) ~ x + tt(x) + z, d, tt = function(t) log(t))}.
#' }
#' @section Interpreting the result:
#' \describe{
#'   \item{Test of a constant effect}{a small p-value means that the hazard ratio of the term changes
#'     over time. With large data sets small, unimportant changes are significant: judge their size
#'     in the table of hazard ratios over time and in \code{plot(x)}.}
#'   \item{Comparison of forms}{\code{LR} and \code{p}: likelihood ratio test of the form against a
#'     constant effect. \code{dAIC}: difference from the smallest AIC of the term; differences below
#'     2 are small (Burnham and Anderson 2002). Forms within 2 of each other describe the data
#'     equally well; prefer the simpler or the one that suits the question (a step for an effect
#'     that is expected to stop, such as surgery).}
#'   \item{Hazard ratio over time}{the quantity to report. The reading says whether the effect weakens
#'     (moves towards 1), strengthens, or changes direction, and near which time.}
#'   \item{Stability}{with \code{bootstrap}: how often each form is chosen. A form chosen in, say,
#'     40\% of the samples is not well determined; report the hazard ratios at a few times (which are
#'     usually stable) rather than the form.}
#'   \item{Fine-Gray model}{the time-varying sHR describes the effect on the subdistribution hazard;
#'     it is not a ratio of risks. \code{predict()} gives the cumulative incidence.}
#' }
#' A sentence for a report: \emph{"The effect of treatment was not constant over time (Grambsch-Therneau
#' test, for a Fine-Gray model the Zhou-Fine-Laird test, Holm-adjusted p = 0.002). A log-linear change in the log
#' hazard ratio fitted best (AIC 6.1 lower
#' than a constant effect); the hazard ratio was 0.52 (95\% CI 0.38 to 0.71) at 6 months and 0.91 (0.67
#' to 1.24) at 3 years. The form was chosen in 81\% of 200 bootstrap samples."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{The model apart from time}{the forms describe how effects change with time; the functional
#'     form of continuous covariates and the absence of interactions are still assumptions.}
#'   \item{Enough events}{every form spends parameters; with fewer than about 10 events per parameter
#'     the comparison is unreliable and the screening test has little power.}
#'   \item{Independent censoring}{as for the model that was fitted; for \code{fg} the censoring
#'     distribution has no covariates unless \code{censoring = ~ ...} was used.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{time_effects() needs a model with covariates}}{the model has only an \code{offset()}, no coefficients.
#'     To examine a known linear predictor \code{lp}, fit it as a covariate, \code{~ lp}.}
#'   \item{\code{forms: give at least one form}}{\code{forms} is empty; name at least one form of the change over time.}
#'   \item{\code{the Kaplan-Meier estimate falls to 0} (a note)}{with delayed entry the time scale \code{"km"} of the test may end at an
#'     early time at which only one subject is at risk; later changes are then not seen by the test. Use \code{transform = "rank"},
#'     or \code{screen = "all"}.}
#'   \item{\code{... was kept constant}}{the model with all chosen forms did not converge (often two
#'     flexible forms for correlated covariates); use \code{fix} or fewer forms.}
#'   \item{\code{smooth forms change at ... quantiles of the event times}}{the subjects at risk, summed over the event times, are more
#'     than \code{max_rows}; each form but the steps is then constant between neighbouring quantiles, a close approximation. With
#'     \code{max_rows = Inf} the forms change at every event time; that needs more time, not more memory.}
#'   \item{Long computing times}{each term and form is a separate fit, and the
#'     bootstrap repeats everything; examine fewer \code{terms} or use fewer \code{forms}.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{predict} (risks from the refitted model), \code{as.data.frame},
#'     \code{plot}, \code{report}, \code{\link{sx_references}(x)}.}
#'   \item{Input}{\code{\link{cox}} (without \code{tt()}), \code{\link{csc}} with the Cox baseline and \code{\link{fg}},
#'     with their strata, delayed entry, weights, clusters, offsets and (for \code{fg}) censoring models.}
#'   \item{Output used by}{\code{\link{adjusted_risk}} (standardised risks from the model with the chosen time-varying
#'     effects).}
#'   \item{Refused, with a message}{models of \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{directcif}},
#'     \code{\link{cifreg_binom}}, \code{\link{pseudo_glm}} and models with \code{frailty()}; the regression generics
#'     (\code{coef}, \code{vcov}) and the prediction measures on the result (evaluate the model it was made from).}
#' }
#' @section Validation:
#' For Cox and cause-specific models the screening test is the test of \code{\link{ph_test}} and agrees with it to
#' \eqn{10^{-8}}; for Fine-Gray models it is computed by the same routine as \code{ph_test} for \code{fg} and agrees with it
#' to \eqn{10^{-10}} with every modifier (delayed entry, case weights, strata, clusters, offset, censoring and entry models;
#' validation of that test: \code{\link{ph_test}}); the
#' fits of the log form agree with \code{cox(..., tt = )}, which agrees with
#' \code{survival::coxph(tt = )}; with every effect constant the Fine-Gray fit reproduces
#' \code{\link{fg}}, and the predictions reproduce those of \code{cox} and \code{fg}. These checks
#' are in the test suite of the package.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{TimeEffects}. \code{x@units} has one element per analysis with
#' \code{screening} (one row per term: \code{chisq}, \code{df}, \code{p}, \code{p_holm},
#' \code{considered}), \code{comparison} (one row per term and form: \code{loglik}, \code{k} parameters,
#' \code{ic}, \code{delta}, \code{lr}, \code{lr_df}, \code{p_lr}, \code{converged}, \code{chosen}),
#' \code{selected} (the form of every term), \code{final} (coefficients, variance, likelihood ratio
#' test of all time-varying terms), \code{effects} (hazard ratios at \code{times}: \code{column},
#' \code{term}, \code{form}, \code{time}, \code{log_hr}, \code{se}, \code{hr}, \code{lower},
#' \code{upper}, \code{p}) and \code{notes}. \code{x@bootstrap}: selection frequencies and percentile
#' intervals.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(x)} \tab tests, the comparison for the terms with a time-varying form, hazard ratios
#'     over time and a reading \cr
#'   \code{summary(x)} \tab also the comparison for every screened term and the constant effects \cr
#'   \code{plot(x, term = NULL, cause = NULL, residuals = TRUE, scale = "ratio", interval, reference, legend, rug, col, lwd)} \tab \eqn{e^{\beta(t)}}
#'     with its band, the constant fit and the scaled Schoenfeld residuals; the axis covers the curve over the central 95\% of the event
#'     times (a form in \eqn{\log t} grows without bound near time 0; \code{ylim} sets another range); each of these layers can be switched off; every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
#'   \code{predict(x, newdata, times, cause = NULL)} \tab survival (\code{cox}) or cumulative incidence (\code{csc}: \code{cause}, by
#'     default 1; \code{fg}: the cause of the fit) \cr
#'   \code{as.data.frame(x, what)} \tab \code{"effects"}, \code{"screening"}, \code{"forms"},
#'     \code{"coefficients"} or \code{"stability"} \cr
#'   \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file} \cr
#'   \code{\link{sx_references}(x)} \tab the references of the methods \cr
#' }
#' @references
#' \emph{Test of proportional hazards and time-varying coefficients}
#'
#' Grambsch PM, Therneau TM (1994) Proportional hazards tests and diagnostics based on weighted
#' residuals. Biometrika 81:515-526.
#'
#' Therneau TM, Grambsch PM (2000) Modeling Survival Data: Extending the Cox Model. Springer,
#' Chapter 6.
#'
#' Hess KR (1994) Assessing time-by-covariate interactions in proportional hazards regression models
#' using cubic spline functions. Stat Med 13:1045-1062.
#'
#' Gray RJ (1992) Flexible methods for analyzing survival data using splines, with applications to
#' breast cancer prognosis. J Am Stat Assoc 87:942-951.
#'
#' Zhou B, Fine JP, Laird G (2013) Goodness-of-fit test for proportional subdistribution hazards model. Stat Med
#' 32:3804-3811.
#'
#' Buchholz A, Sauerbrei W (2011) Comparison of procedures to assess non-linear and time-varying
#' effects in multivariable models for survival data. Biom J 53:308-331.
#'
#' \emph{Multiple testing and model choice}
#'
#' Holm S (1979) A simple sequentially rejective multiple test procedure. Scand J Stat 6:65-70.
#'
#' Akaike H (1974) A new look at the statistical model identification. IEEE Trans Automat Contr
#' 19:716-723.
#'
#' Schwarz G (1978) Estimating the dimension of a model. Ann Stat 6:461-464.
#'
#' Burnham KP, Anderson DR (2002) Model Selection and Multimodel Inference, 2nd ed. Springer.
#'
#' \emph{Fine-Gray model and variance}
#'
#' Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
#' J Am Stat Assoc 94:496-509.
#'
#' Geskus RB (2011) Cause-specific cumulative incidence estimation and the Fine and Gray model under
#' both left truncation and right censoring. Biometrics 67:39-49.
#'
#' Lin DY, Wei LJ (1989) The robust inference for the Cox proportional hazards model. J Am Stat Assoc
#' 84:1074-1078.
#'
#' Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall.
#'
#' All references: \code{sx_references("time_effects")}.
#' @seealso
#' \code{\link{ph_test}} (the test and residual plot), \code{\link{cox}} (\code{tt()} and
#' \code{strata()}), \code{\link{tt_effect}}, \code{\link{fg}}, \code{\link{csc}},
#' \code{\link{model_scan}}, \code{\link{rmst}} (a summary that needs no proportional hazards).
#' @examples
#' set.seed(4)
#' n <- 400
#' x <- rbinom(n, 1, 0.5); z <- rnorm(n)
#' t <- rweibull(n, ifelse(x == 1, 0.7, 1.4), 3 * exp(-0.3 * z)); cens <- runif(n, 0, 6)
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x, z = z)
#'
#' fit <- cox(Event(time, status) ~ x + z, d)
#' te <- time_effects(fit)
#' te                                   # x: time-varying, z: constant
#' plot(te)
#' as.data.frame(te)                    # hazard ratios over time
#' predict(te, data.frame(x = 0:1, z = 0), times = c(1, 2, 4))
#'
#' ## a pre-specified form, and your own function of time
#' time_effects(fit, fix = list(x = "piecewise"), breaks = 1)
#' time_effects(fit, forms = list("constant", "log", sqrt = function(t) sqrt(t)))
#' ## the number of threads changes the time only, not the numbers (see "Making the run faster")
#' time_effects(fit, threads = 1)
#'
#' \donttest{
#' ## stability of the choice and intervals that include it
#' te_b <- time_effects(fit, forms = c("constant", "log"), bootstrap = 50)
#' summary(te_b)
#' report(te_b, file = tempfile(fileext = ".html"))
#'
#' ## Fine-Gray model: time-varying subdistribution hazard ratios
#' set.seed(5)
#' n <- 400
#' g <- factor(sample(c("A", "B", "C"), n, TRUE))
#' t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8)
#' d2 <- data.frame(g, time = pmin(t1, t2, cens))
#' d2$status <- ifelse(d2$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' time_effects(fg(Event(time, status) ~ g, d2, cause = 1))
#' }
#' @aliases TimeEffects
#' @section Making the run faster:
#' Almost all of the time goes into fitting one model for every form of every covariate; these models are independent and are
#' fitted at the same time on \code{threads} threads. The default is 2. On a computer with more processors give more, for
#' example \code{time_effects(fit, threads = 8)}; \code{parallel::detectCores()} shows how many logical processors there are
#' (leave one or two for other work). The estimates are the same for every number of threads. Further ways to shorten the run,
#' which \emph{do} change what is computed: fewer forms (\code{forms = c("constant", "log")}; the step form tries several
#' change points and is the most expensive one unless \code{breaks} is given), only the covariates of interest
#' (\code{terms = }), and no bootstrap (\code{bootstrap = 0}, the default) until the forms have been looked at. The data are
#' never split at the event times, so memory is no limit.
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
time_effects <- function(fit, forms = c("constant", "log", "piecewise", "spline"), terms = NULL, fix = NULL,
                         screen = c("holm", "unadjusted", "all"), alpha = 0.05, criterion = c("aic", "bic"),
                         transform = c("km", "rank", "identity", "log"), df = 3L, breaks = NULL, times = NULL,
                         level = 0.95, bootstrap = 0L, seed = NULL, rng = c("R", "core"),
                         max_rows = 5e7, threads = 2L) {
  .sx_check_args()
  .check_threads(threads)
  if (!is.numeric(max_rows) || length(max_rows) != 1L || is.na(max_rows) || max_rows < 1) stop("max_rows must be one number, 1 or larger (Inf: no limit)", call. = FALSE)
  seed <- .resolve_seed(seed, rng, need = isTRUE(bootstrap > 0L))
  cl <- match.call()
  screen <- match.arg(screen); criterion <- match.arg(criterion); transform <- match.arg(transform)
  if (!is.numeric(alpha) || length(alpha) != 1L || !(alpha > 0 && alpha < 1)) stop("alpha must be a number between 0 and 1", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be a number between 0 and 1", call. = FALSE)
  df <- as.integer(df)
  if (length(df) != 1L || is.na(df) || df < 1L || df > 8L) stop("df must be an integer from 1 to 8", call. = FALSE)
  bootstrap <- as.integer(bootstrap)
  if (length(bootstrap) != 1L || is.na(bootstrap) || bootstrap < 0L || bootstrap > 1e6) stop("bootstrap must be 0 or a number of resamples (at most 1000000)", call. = FALSE)
  if (bootstrap > 0L && bootstrap < 20L) stop("bootstrap: use at least 20 resamples (200 or more for intervals)", call. = FALSE)
  if (!is.null(times) && (!is.numeric(times) || any(!is.finite(times)) || any(times <= 0)))
    stop("times must be positive numbers", call. = FALSE)
  if (!is.null(breaks) && (!is.numeric(breaks) || !length(breaks) || any(!is.finite(breaks)) || any(breaks <= 0)))
    stop("breaks must be positive numbers (times at which the effect may change)", call. = FALSE)
  raw <- .te_raw(fit)
  if (is.data.frame(fix)) stop("fix must be a named list or character vector: term = form", call. = FALSE)
  if (!is.null(fix)) fix <- as.list(fix)
  spec <- list(forms = .te_form_specs(forms), fix = fix, screen = screen, alpha = alpha, criterion = criterion,
               transform = transform, df = df, breaks = breaks, level = level, max_rows = max_rows, threads = as.integer(threads))
  spec$terms <- .te_terms_arg(terms, raw)
  .te_check_fix(fix, raw, spec$forms)
  units <- lapply(raw$units, function(k) .te_unit(raw, k, spec, times = times, keep = TRUE))
  names(units) <- vapply(units, `[[`, character(1), "label")
  boot <- NULL
  if (bootstrap > 0L) boot <- .te_bootstrap(raw, spec, units, bootstrap, seed)
  TimeEffects(model_call = cl, fit = fit, kind = raw$kind, units = units,
              settings = c(spec[setdiff(names(spec), "forms")], if (bootstrap > 0L) list(seed = as.integer(seed))),
              forms = vapply(spec$forms, `[[`, character(1), "name"), bootstrap = boot, level = level)
}

# ----------------------------------------------------------------------------------------------
# input: the fitted model
# ----------------------------------------------------------------------------------------------
# rows M less the column means of X in the columns that lie far from 0 (mean above 16 standard deviations, as in the fits). The products x B(t) of a covariate
# far from 0 are otherwise almost collinear. The partial likelihood does not change: at every event time the shift is common to the subjects at risk.
.te_centred <- function(X, M = X) {
  r <- .C(SX_far_columns, nrow(X), ncol(X), .rm(X), far = integer(ncol(X)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "covariates")
  for (j in which(r$far == 1L)) M[, j] <- .sx_ew("sub", M[, j], .sx_colmeans(X[, j, drop = FALSE]))
  M
}

.te_raw <- function(fit) {
  if (.sx_is_landmark_super(fit))
    stop("time_effects() does not take a landmark supermodel: its coefficients are effects on the window after a landmark, ",
         "stacked over the landmarks; describe their change with the landmark time by landmark_effect = in landmark(), or give ",
         "time_effects() a model of the whole follow-up (cox(), csc(), fg())", call. = FALSE)
  if (S7::S7_inherits(fit, CoxFit)) {
    if (!is.null(fit@tt)) stop("fit already has tt() terms; give time_effects() the model without them", call. = FALSE)
    kind <- "cox"; units <- NA_integer_; ties <- fit@ties; w <- fit@weights; robust <- isTRUE(fit@robust)
  } else if (S7::S7_inherits(fit, CSCFit)) {
    kind <- "csc"; units <- seq_len(fit@K); ties <- fit@ties; w <- NULL; robust <- isTRUE(fit@robust)
  } else if (S7::S7_inherits(fit, FineGrayFit)) {
    kind <- "fg"; units <- fit@cause; ties <- "breslow"; w <- fit@weights; robust <- TRUE
  } else if (S7::S7_inherits(fit, FrailtyFit)) {
    stop("time_effects() is not available for models with frailty(); give it the model without frailty()", call. = FALSE)
  } else {
    stop("time_effects() takes a model fitted by cox(), by csc() with a Cox baseline, or by fg(); this is an object of class ",
         sub("^SurvX::", "", class(fit)[1L]), call. = FALSE)
  }
  .sx_need_covariates(fit, "time_effects()")
  X <- .te_centred(fit@X)
  asg <- attr(fit@X, "assign")
  labs <- attr(fit@terms, "term.labels")
  if (is.null(asg) || length(asg) != ncol(X) || is.null(labs) || any(asg < 1L) || any(asg > length(labs))) {
    asg <- seq_len(ncol(X)); labs <- colnames(X)
  }
  term_of <- labs[asg]
  if (any(!is.finite(fit@time)) || any(fit@time <= 0))
    stop("time_effects() needs positive event and censoring times", call. = FALSE)
  strata <- fit@strata
  cluster <- fit@cluster
  # offsets (ADR-011): one vector for cox and fg, one per cause for csc (shared + cause part), NULL where there is none
  offset <- if (kind == "csc") NULL else fit@offset
  offsets <- if (kind == "csc" && .csc_has_offset(fit)) lapply(seq_len(fit@K), function(k) .csc_offset(fit, k)) else NULL
  list(kind = kind, offset = offset, offsets = offsets, cens_group = if (kind == "fg") fit@cens_group else NULL,
       cens_z = if (kind == "fg") fit@cens_z else NULL, trunc_z = if (kind == "fg") fit@trunc_z else NULL, fit = fit, units = units, time = fit@time, status = fit@status, X = X, term_of = term_of,
       entry = fit@entry, w = w, strata = strata, cluster = cluster, ties = ties,
       robust = robust, n = length(fit@time))
}

.te_terms_arg <- function(terms, raw) {
  all <- unique(raw$term_of)
  if (is.null(terms)) return(all)
  bad <- setdiff(terms, all)
  if (length(bad)) stop("terms not in the model: ", paste(bad, collapse = ", "), "; available: ", paste(all, collapse = ", "), call. = FALSE)
  terms
}

.te_check_fix <- function(fix, raw, forms) {
  if (is.null(fix)) return(invisible(TRUE))
  if (!is.list(fix) && !is.character(fix)) stop("fix must be a named list or character vector: term = form", call. = FALSE)
  fix <- as.list(fix)
  if (is.null(names(fix)) || any(names(fix) == "")) stop("fix must be named by term, for example fix = list(age = \"log\")", call. = FALSE)
  bad <- setdiff(names(fix), unique(raw$term_of))
  if (length(bad)) stop("fix: terms not in the model: ", paste(bad, collapse = ", "), call. = FALSE)
  fn <- vapply(forms, `[[`, character(1), "name")
  badf <- setdiff(unlist(fix), fn)
  if (length(badf)) stop("fix: forms not among 'forms': ", paste(badf, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

# ----------------------------------------------------------------------------------------------
# forms of a time-varying effect: the log hazard ratio of column x is beta + gamma' B(t)
# ----------------------------------------------------------------------------------------------
.te_builtin <- c("constant", "log", "linear", "piecewise", "spline")

.te_form_specs <- function(forms) {
  if (is.function(forms)) stop("forms: give a list, for example list(\"constant\", sqrt = function(t) sqrt(t))", call. = FALSE)
  f <- as.list(forms)
  if (!length(f)) stop("forms: give at least one form of the change over time, for example c(\"constant\", \"log\")", call. = FALSE)
  nm <- names(f) %||% rep("", length(f))
  out <- list()
  for (i in seq_along(f)) {
    v <- f[[i]]
    if (is.character(v) && length(v) == 1L) {
      if (!v %in% .te_builtin) stop("unknown form '", v, "'; built-in forms: ", paste(.te_builtin, collapse = ", "),
                                    "; your own forms are functions of time, for example sqrt = function(t) sqrt(t)", call. = FALSE)
      out[[length(out) + 1L]] <- list(name = v, type = v, fun = NULL)
    } else if (is.function(v)) {
      if (!nzchar(nm[i])) stop("forms: a function of time needs a name, for example list(sqrt = function(t) sqrt(t))", call. = FALSE)
      if (nm[i] %in% .te_builtin) stop("forms: '", nm[i], "' is the name of a built-in form; choose another name", call. = FALSE)
      out[[length(out) + 1L]] <- list(name = nm[i], type = "user", fun = v)
    } else stop("forms: every element must be the name of a built-in form or a named function of time", call. = FALSE)
  }
  nms <- vapply(out, `[[`, character(1), "name")
  if (anyDuplicated(nms)) stop("forms: names must be unique", call. = FALSE)
  if (!"constant" %in% nms) out <- c(list(list(name = "constant", type = "constant", fun = NULL)), out)
  out
}

# turn a form specification into a basis for the event times et of one unit: list with the basis
# function B(t) (a matrix with q columns), q, the number of parameters spent on choosing it
# (a change point estimated from the data), a label and a description for the reader
.te_basis <- function(fs, et, df, breaks, brk = NULL) {
  tmin <- min(et)
  tm <- .sx_quantile(et, 0.5)                           # the median of the event times
  # the built-in forms are evaluated by the C++ core (survcore/timeeffects.hpp)
  core <- function(form, b = numeric(0), kn = numeric(0), bk = c(0, 1)) {
    q <- switch(form, 1L, 1L, length(b), length(kn) + 1L)
    function(t) {
      t <- as.double(t); nt <- length(t)
      r <- .C(SX_te_basis, as.integer(form), as.integer(nt), t, as.double(tmin), as.double(tm), length(b), as.double(b),
              length(kn), as.double(kn), as.double(bk[1L]), as.double(bk[2L]), out = double(nt * q), rc = integer(1),
              NAOK = TRUE, PACKAGE = "SurvX")
      .sx_rc(r$rc, "time function")
      .matrix_rm(r$out, nt, q)
    }
  }
  switch(fs$type,
    constant = list(name = "constant", q = 0L, extra = 0L, B = NULL, label = "constant",
                    describe = "constant over time (proportional hazards)"),
    log = list(name = fs$name, q = 1L, extra = 0L, B = core(1L), tmed = tm,
               label = "log-linear in time", describe = paste0("log hazard ratio changes linearly in log(time); centred at t = ", format(signif(tm, 3L)))),
    linear = list(name = fs$name, q = 1L, extra = 0L, B = core(2L), tmed = tm,
                  label = "linear in time", describe = paste0("log hazard ratio changes linearly in time; centred at t = ", format(signif(tm, 3L)))),
    piecewise = {
      b <- brk %||% breaks
      b <- sort(unique(b))
      list(name = fs$name, q = length(b), extra = if (is.null(breaks)) 1L else 0L,
           B = core(3L, b = b),
           breaks = b, label = if (length(b) == 1L) paste0("step at t = ", format(signif(b, 3L))) else "steps",
           describe = paste0("one hazard ratio before and one after t = ", paste(format(signif(b, 3L)), collapse = ", "),
                             if (is.null(breaks)) " (change point chosen from the data)" else ""))
    },
    spline = {
      lt <- .sx_ew("log", et)
      kn <- if (df > 1L) .sx_quantile(lt, .sx_ew("div", seq_len(df - 1L), df), type = 7L) else numeric(0)
      bk <- range(lt)
      list(name = fs$name, q = df, extra = 0L, B = core(4L, kn = kn, bk = bk),
           knots = kn, boundary = bk, label = paste0("spline in log time (", df, " df)"),
           describe = paste0("smooth change: natural cubic spline in log(time) with ", df, " degrees of freedom"))
    },
    user = {
      g <- fs$fun
      test <- g(et)
      m <- if (is.null(dim(test))) matrix(test, ncol = 1L) else as.matrix(test)
      if (nrow(m) != length(et) || any(!is.finite(m)))
        stop("form '", fs$name, "': the function must return one finite value (or row) per time; log(t) needs t > 0", call. = FALSE)
      list(name = fs$name, q = ncol(m), extra = 0L,
           B = function(t) { r <- g(t); if (is.null(dim(r))) matrix(r, ncol = 1L) else as.matrix(r) },
           label = paste0("user form '", fs$name, "'"), describe = paste0("your function of time '", fs$name, "'"))
    })
}

# ----------------------------------------------------------------------------------------------
# one analysis unit: the Cox model, one cause of a cause-specific model, or the Fine-Gray model
# ----------------------------------------------------------------------------------------------
.te_rows <- function(raw, k) {
  n <- raw$n
  if (raw$kind == "fg") {
    e <- .fg_expand_ext(raw$time, raw$status, raw$entry, k, raw$w, raw$cens_group, raw$fit@entry_weights %||% "zhang",
                        strata = raw$strata, cens_z = raw$cens_z, trunc_z = raw$trunc_z)
    sb <- function(v) if (is.null(v)) NULL else v[e$id]
    return(list(start = e$start, stop = e$stop, status = as.integer(e$status), w = e$w, strata = sb(raw$strata), id = e$id,
                X = raw$X[e$id, , drop = FALSE], cluster = if (is.null(raw$cluster)) e$id else raw$cluster[e$id], has_entry = TRUE,
                offset = sb(raw$offset)))
  }
  st <- if (raw$kind == "csc") as.integer(raw$status == k) else as.integer(raw$status)
  list(start = raw$entry %||% rep(0, n), stop = raw$time, status = st, w = raw$w, strata = raw$strata, id = seq_len(n),
       X = raw$X, cluster = raw$cluster, has_entry = !is.null(raw$entry),
       offset = if (raw$kind == "csc") raw$offsets[[k]] else raw$offset)
}

.te_cox <- function(start, stop, status, X, w, ties, strata, entry_used, offset = NULL) {
  r <- tryCatch(.cox_fit(stop, status, X, w, ties, 50L, 1e-9, if (entry_used) start else NULL, strata, offset),
                error = function(e) NULL)
  if (is.null(r) || !isTRUE(r$converged) || !is.finite(r$loglik) || !all(is.finite(r$coefficients))) return(NULL)
  r
}

# Cox models of the rows u of one analysis with the terms x[, src] * B[, bcol](t), fitted by the core without splitting the follow-up (Therneau &
# Grambsch 2000, sec. 6.2, 6.5): the arguments shared by the C routines sc_coxph_tv_*. B holds the functions of time at the event times et
.te_tv_args <- function(u, ties) c(.cox_args(u$stop, u$status, u$X, u$w, u$start, u$strata, u$offset), list(as.integer(ties == "efron")))
.te_time_args <- function(et, B) list(length(et), as.double(et), as.integer(ncol(B)), if (ncol(B)) .rm(B) else double(1))

# many models in one call; per job the log-likelihood, whether it converged, the coefficients and their variance
.te_fit_batch <- function(u, ties, et, B, jobs, threads) {
  nfit <- length(jobs)
  src <- as.integer(unlist(lapply(jobs, `[[`, "src"))); bcol <- as.integer(unlist(lapply(jobs, `[[`, "bcol")))
  q <- vapply(jobs, function(j) length(j$src), integer(1)); P <- ncol(u$X) + q
  r <- do.call(.C, c(list(SX_coxph_tv_batch), .te_tv_args(u, ties), list(50L, 1e-9), .te_time_args(et, B),
                     list(as.integer(nfit), c(0L, as.integer(cumsum(q))), if (length(src)) src else integer(1), if (length(bcol)) bcol else integer(1),
                          as.integer(threads), loglik = double(nfit), converged = integer(nfit), beta = double(sum(P)), var = double(sum(P * P)),
                          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "time_effects")
  list(loglik = r$loglik, converged = r$converged == 1L, beta = r$beta, var = r$var)
}

# the final model d of .te_design(); NULL when the fit failed
.te_fit_final <- function(u, ties, et, d) {
  r <- tryCatch(.te_fit_batch(u, ties, et, d$B, list(list(src = d$src, bcol = seq_along(d$src) - 1L)), 1L), error = function(e) NULL)
  if (is.null(r) || !r$converged) return(NULL)
  P <- length(r$beta)
  list(coefficients = stats::setNames(r$beta, d$names), vcov = .matrix_rm(r$var, P, P, list(d$names, d$names)), loglik = r$loglik)
}

# the variance of Lin & Wei (1989) from the score residuals summed over the rows of a cluster
.te_robust <- function(u, ties, et, d, fin, cluster) {
  n <- length(u$stop); P <- length(fin$coefficients); q <- length(d$src); V <- fin$vcov
  r <- do.call(.C, c(list(SX_coxph_tv_score), .te_tv_args(u, ties), .te_time_args(et, d$B),
                     list(q, if (q) d$src else integer(1), if (q) seq_len(q) - 1L else integer(1), as.double(fin$coefficients), U = double(n * P),
                          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "score residuals")
  cl <- match(cluster, unique(cluster)) - 1L
  r <- .C(SX_sandwich, as.integer(n), as.integer(P), r$U, 1L, as.integer(cl), as.integer(max(cl) + 1L), .rm(V), out = double(P * P), rc = integer(1),
          PACKAGE = "SurvX")
  .sx_rc(r$rc, "robust variance")
  .matrix_rm(r$out, P, P, dimnames(V))
}

# cumulative baseline hazard of a final model at the event times of every stratum
.te_baseline <- function(tv, b) {
  n <- length(tv$rows$stop); q <- length(tv$src)
  r <- do.call(.C, c(list(SX_coxph_tv_baseline), .te_tv_args(tv$rows, tv$ties), .te_time_args(tv$et, tv$B),
                     list(q, if (q) tv$src else integer(1), if (q) seq_len(q) - 1L else integer(1), as.double(b), time = double(n), cumhaz = double(n),
                          stratum = integer(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "baseline hazard")
  k <- seq_len(r$m)
  data.frame(time = r$time[k], cumhaz = r$cumhaz[k], stratum = r$stratum[k])
}

# cut every row (start, stop] at the event times et strictly inside it (as cox() does for tt()); C++ core
.te_split <- function(start, stop, status, et) {
  n <- length(stop); cap <- .te_split_size(start, stop, et)
  r <- .C(SX_te_split, as.integer(n), as.double(start), as.double(stop), as.integer(status), length(et), as.double(et),
          as.integer(cap), idx = integer(cap), s0 = double(cap), s1 = double(cap), st = integer(cap), nrow = integer(1), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "splitting of follow-up")
  k <- seq_len(r$nrow)
  list(idx = r$idx[k] + 1L, stop = r$s1[k], start = r$s0[k], status = r$st[k])
}

.te_split_size <- function(start, stop, et) {
  r <- .C(SX_te_split_size, length(stop), as.double(start), as.double(stop), length(et), as.double(et), out = double(1),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "splitting of follow-up")
  r$out
}

# the time scale of the score test: a transform code of the C++ core (weighted Kaplan-Meier for
# Fine-Gray rows with censoring weights)
.te_gfun <- function(transform, time, status, entry, w, weighted) {
  if (transform == "km" && weighted) "km_weighted" else transform
}

# score test of a constant effect (Grambsch & Therneau 1994), per column, per term and globally (C++ core)
.te_zph <- function(time, status, X, beta, vcov, gfun, w, entry, strata, term_of, offset = NULL, efron = FALSE) {
  z <- .ph_core(time, status, X, beta, vcov, gfun, w, entry, strata, term_of, offset, efron)
  r <- z$r; p <- ncol(X)
  list(columns = data.frame(column = colnames(X), term = term_of, chisq = r$chi_col, df = 1L, p = r$p_col, stringsAsFactors = FALSE),
       terms = data.frame(term = z$terms, chisq = r$chi_term, df = as.integer(r$df_term), p = r$p_term, stringsAsFactors = FALSE),
       global = c(chisq = r$chi_glob, df = p, p = r$p_glob),
       resid = list(time = r$ev_time[z$k], g = r$g[z$k], y = z$scaled))
}

# score test of proportional subdistribution hazards of ph_test(fg) on the data of `raw` (the fit or a resample):
# Zhou, Fine & Laird (2013), sec. 2, with the extension of ADR-025 (C++ core sc_fg_psh_test)
.te_psh <- function(raw, k, beta, transform, term_of) {
  terms <- unique(term_of)
  r <- .psh_compute(raw$time, raw$status, raw$entry, k, raw$X, raw$w, raw$offset, raw$strata, raw$cens_group, raw$cens_z,
                    raw$trunc_z, raw$fit@entry_weights, raw$cluster, beta, transform, match(term_of, terms) - 1L, length(terms))
  q <- length(terms); p <- ncol(raw$X)
  list(columns = data.frame(column = colnames(raw$X), term = term_of, chisq = r$chi_col, df = 1L, p = r$p_col, stringsAsFactors = FALSE),
       terms = data.frame(term = terms, chisq = r$chi_term[seq_len(q)], df = as.integer(r$df_term[seq_len(q)]), p = r$p_term[seq_len(q)],
                          stringsAsFactors = FALSE),
       global = c(chisq = r$chi_glob, df = p, p = r$p_glob), scale = list(time = r$ev_time[seq_len(r$nd)], g = r$g[seq_len(r$nd)]))
}

# the products x_j * B(t) of the chosen forms: B the functions of time for the event times et, evaluated at the times `at` (steps: at et), src their covariate columns (0-based), map for every
# column its form, the positions of its products (tv) and its functions of time
.te_design <- function(Xs, et, at, term_of, sel, bases) {
  map <- list(); off <- ncol(Xs); Bs <- list(); src <- integer(0); nm <- colnames(Xs)
  for (j in seq_len(ncol(Xs))) {
    tm <- term_of[j]; f <- sel[[tm]] %||% "constant"
    b <- bases[[tm]][[f]] %||% NULL
    if (is.null(b) || b$q == 0L) { map[[j]] <- list(col = j, form = "constant", tv = integer(0), basis = NULL); next }
    Bm <- b$B(if (is.null(b$breaks)) at else et); q <- ncol(Bm)
    Bs[[length(Bs) + 1L]] <- Bm
    src <- c(src, rep.int(j - 1L, q))
    map[[j]] <- list(col = j, form = f, tv = off + seq_len(q), basis = b)
    nm <- c(nm, paste0(colnames(Xs)[j], ":", f, if (q > 1L) seq_len(q) else ""))
    off <- off + q
  }
  list(B = if (length(Bs)) unname(do.call(cbind, Bs)) else matrix(0, length(at), 0L), src = src, map = map, names = nm)
}

.te_ic <- function(ll, k, d, criterion) if (criterion == "aic") .sx_aic(ll, k) else .sx_bic(ll, k, d)

.te_unit <- function(raw, k, spec, times = NULL, keep = TRUE) {
  u <- .te_rows(raw, k)
  label <- switch(raw$kind, cox = "the event", csc = paste("cause", k), fg = paste("cause", k, "(subdistribution)"))
  term_of <- raw$term_of
  terms <- unique(term_of)
  w1 <- u$w %||% rep(1, length(u$stop))
  nev <- sum(u$status == 1L & w1 > 0)
  if (nev < 5L) stop(label, ": too few events (", nev, ")", call. = FALSE)
  # constant model on the unit's rows
  r0 <- .te_cox(u$start, u$stop, u$status, u$X, u$w, raw$ties, u$strata, u$has_entry, u$offset)
  if (is.null(r0)) stop(label, ": the model with constant effects did not converge", call. = FALSE)
  # screening: Cox and cause-specific models the test of Grambsch & Therneau (1994) as in ph_test(); Fine-Gray models the test
  # of Zhou, Fine & Laird (2013) as in ph_test(fg) (ADR-025, item 7f), with the scaled Schoenfeld residuals of the weighted
  # rows kept for the plot only
  gf <- .te_gfun(spec$transform, u$stop, u$status, if (u$has_entry) u$start else NULL, w1,
                 weighted = raw$kind == "fg")
  zp <- if (raw$kind == "fg" && !keep) NULL else
    tryCatch(.te_zph(u$stop, u$status, u$X, r0$coefficients, r0$vcov, gf, u$w, if (u$has_entry) u$start else NULL,
                     u$strata, term_of, u$offset, identical(raw$ties, "efron")), error = function(e) NULL)
  if (raw$kind == "fg") {
    zf <- tryCatch(.te_psh(raw, k, r0$coefficients, spec$transform, term_of), error = function(e) NULL)
    zp <- if (is.null(zf)) NULL else c(zf, list(resid = if (is.null(zp)) NULL else zp$resid))
  }
  notes <- character(0)
  if (keep && is.null(zp)) notes <- "the test of a constant effect could not be computed, so no term was flagged by it; use screen = \"all\""
  if (keep && !is.null(zp) && spec$transform == "km") {
    sc <- if (raw$kind == "fg") zp$scale else zp$resid
    km0 <- .ph_km_zero(sc$time, sc$g)
    if (!is.null(km0)) notes <- paste("the test of a constant effect:", km0)
  }
  scr <- if (is.null(zp)) data.frame(term = terms, chisq = NA_real_, df = NA_integer_, p = NA_real_) else zp$terms
  scr$p_holm <- if (all(is.na(scr$p))) NA_real_ else .sx_p_holm(scr$p)
  scr$considered <- switch(spec$screen,
                           holm = !is.na(scr$p_holm) & scr$p_holm < spec$alpha,
                           unadjusted = !is.na(scr$p) & scr$p < spec$alpha,
                           all = rep(TRUE, nrow(scr)))
  scr$considered <- scr$considered & scr$term %in% spec$terms
  fixed <- spec$fix %||% list()
  scr$considered[scr$term %in% names(fixed)] <- TRUE
  # the forms are evaluated at the event times; where the subjects at risk at all of them together are more than max_rows, at the next one of
  # some quantiles of the event times
  et <- sort(unique(u$stop[u$status == 1L & w1 > 0]))
  grid <- FALSE; at <- et
  if (.te_split_size(u$start, u$stop, et) > spec$max_rows) {
    m <- 3200L
    repeat {
      cut <- unique(.sx_quantile(et, .sx_seq(0, 1, m), type = 1L))
      if (.te_split_size(u$start, u$stop, cut) <= spec$max_rows || m <= 25L) break
      m <- m %/% 2L
    }
    grid <- TRUE; at <- cut[findInterval(et, cut, left.open = TRUE) + 1L]
  }
  cluster <- u$cluster %||% (if (raw$robust) u$id else NULL)
  base <- r0
  # bases of every form for every term (piecewise without breaks: change point by profile likelihood)
  bases <- list()
  # one row of the comparison table per term and form; the columns grow as vectors and become one
  # data frame at the end (no data frame per row)
  cc <- list(term = character(0), form = character(0), label = character(0), loglik = numeric(0), npar = integer(0),
             extra = integer(0), converged = logical(0))
  add_comp <- function(term, form, label, loglik, npar, extra, converged) {
    cc$term <<- c(cc$term, term); cc$form <<- c(cc$form, form); cc$label <<- c(cc$label, label)
    cc$loglik <<- c(cc$loglik, as.double(loglik)); cc$npar <<- c(cc$npar, as.integer(npar))
    cc$extra <<- c(cc$extra, as.integer(extra)); cc$converged <<- c(cc$converged, as.logical(converged))
  }
  # every form of every term is a separate model of the same rows: they are collected and fitted together by the core
  # (on spec$threads threads), then entered in the table in the order of the terms and forms
  jobs <- list(); bmat <- list(); seen <- list(); nb <- 0L; nj <- 0L
  columns_of <- function(key, b) {
    if (is.null(seen[[key]])) {
      Bm <- b$B(if (is.null(b$breaks)) at else et)               # steps cost the same for every number of times
      bmat[[length(bmat) + 1L]] <<- Bm
      seen[[key]] <<- nb + seq_len(ncol(Bm)) - 1L
      nb <<- nb + ncol(Bm)
    }
    seen[[key]]
  }
  job <- function(key, b) {
    bc <- columns_of(key, b); j <- which(term_of == terms_tm) - 1L
    nj <<- nj + 1L
    jobs[[nj]] <<- list(src = rep(j, each = length(bc)), bcol = rep(bc, times = length(j)))
    nj
  }
  plan <- list()
  for (tm in terms) {
    bases[[tm]] <- list()
    cand <- scr$considered[scr$term == tm]
    if (!cand && (!keep || !tm %in% spec$terms)) next
    terms_tm <- tm
    for (ifs in seq_along(spec$forms)) {
      fs <- spec$forms[[ifs]]
      if (fs$type == "constant") {
        bases[[tm]][["constant"]] <- .te_basis(fs, et, spec$df, spec$breaks)
        plan[[length(plan) + 1L]] <- list(term = tm, form = "constant")
        next
      }
      if (fs$type == "piecewise" && is.null(spec$breaks)) {
        cands <- unique(.sx_quantile(et, .sx_seq_by(0.2, 0.8, 0.1), type = 1L))
        bs <- lapply(cands, function(b0) .te_basis(fs, et, spec$df, NULL, brk = b0))
        id <- integer(length(bs))
        for (i in seq_along(bs)) id[i] <- job(paste(ifs, i), bs[[i]])
        plan[[length(plan) + 1L]] <- list(term = tm, form = fs$name, jobs = id, bases = bs, search = TRUE)
        next
      }
      bb <- tryCatch(.te_basis(fs, et, spec$df, spec$breaks), error = function(e) e)
      if (inherits(bb, "error")) stop(conditionMessage(bb), call. = FALSE)
      plan[[length(plan) + 1L]] <- list(term = tm, form = fs$name, jobs = job(paste(ifs), bb), bases = list(bb), search = FALSE)
    }
  }
  fits <- if (nj) .te_fit_batch(u, raw$ties, et, do.call(cbind, bmat), jobs, spec$threads %||% 1L)
  for (pl in plan) {
    tm <- pl$term
    if (is.null(pl$jobs)) { add_comp(tm, "constant", "constant", base$loglik, length(base$coefficients), 0L, TRUE); next }
    ll <- fits$loglik[pl$jobs]; ok <- which(fits$converged[pl$jobs])
    if (pl$search) {                                    # piecewise without breaks: the change point of highest likelihood
      if (!length(ok)) { add_comp(tm, pl$form, "step", NA_real_, NA_integer_, 1L, FALSE); next }
      i <- ok[.sx_which_min(.sx_ew("neg", ll[ok]))]
    } else i <- 1L
    bb <- pl$bases[[i]]; good <- fits$converged[pl$jobs[i]]
    bases[[tm]][[pl$form]] <- bb
    add_comp(tm, pl$form, bb$label, if (good) ll[i] else NA_real_,
             if (good) length(base$coefficients) + length(jobs[[pl$jobs[i]]]$src) else NA_integer_,
             if (pl$search) 1L else bb$extra, good)
  }
  comp <- .df(cc)
  comp$k <- comp$npar + comp$extra
  comp$ic <- .te_ic(comp$loglik, comp$k, nev, spec$criterion)
  ll0 <- base$loglik
  comp$lr_df <- comp$k - length(base$coefficients)
  # in a bootstrap sample without a flagged term there is nothing to compare: every effect is constant there
  t <- if (nrow(comp)) .sx_lr(comp$loglik, ll0, comp$lr_df) else list(stat = numeric(0), p = numeric(0))
  comp$lr <- t$stat
  comp$p_lr <- ifelse(comp$lr_df > 0 & is.finite(comp$lr), t$p, NA_real_)
  comp$delta <- rep(NA_real_, nrow(comp))
  sel <- list()
  for (tm in terms) {
    i <- which(comp$term == tm)
    if (!length(i)) { sel[[tm]] <- "constant"; next }
    comp$delta[i] <- .sx_ew("sub", comp$ic[i], .sx_reduce("min", comp$ic[i], na.rm = TRUE))
    if (!is.null(fixed[[tm]])) { sel[[tm]] <- fixed[[tm]]; next }
    if (!scr$considered[scr$term == tm]) { sel[[tm]] <- "constant"; next }
    ok <- i[comp$converged[i] & is.finite(comp$ic[i])]
    sel[[tm]] <- if (length(ok)) comp$form[ok][.sx_which_min(comp$ic[ok])] else "constant"
  }
  comp$chosen <- comp$form == vapply(comp$term, function(tm) sel[[tm]], character(1))
  # final model with every chosen form; terms whose form makes the joint model fail fall back to constant
  repeat {
    dsg <- .te_design(u$X, et, at, term_of, sel, bases)
    fin <- .te_fit_final(u, raw$ties, et, dsg)
    if (!is.null(fin)) break
    tv <- names(sel)[vapply(sel, function(f) f != "constant", logical(1)) & !names(sel) %in% names(fixed)]
    if (!length(tv)) stop(label, ": the final model did not converge", call. = FALSE)
    gain <- vapply(tv, function(tm) {
      i <- comp$term == tm
      .sx_ew("sub", comp$ic[i & comp$form == "constant"][1L], comp$ic[i & comp$form == sel[[tm]]][1L])
    }, numeric(1))
    drop1 <- tv[.sx_which_min(gain)]
    notes <- c(notes, paste0("the joint model with all chosen forms did not converge; '", drop1, "' was kept constant"))
    sel[[drop1]] <- "constant"
  }
  comp$chosen <- comp$form == vapply(comp$term, function(tm) sel[[tm]], character(1))
  vm <- fin$vcov
  if (!is.null(cluster)) fin$vcov <- .te_robust(u, raw$ties, et, dsg, fin, cluster)
  # weights from Cox models (censoring = , truncation = ): the sandwich of the exact influence of every case weight, which includes
  # the estimation of the two Cox models (core, sc_fg_tv_var); is
  # not available with model strata or censoring groups
  if (keep && raw$kind == "fg" && !is.null(raw$cens_z) && !is.null(cluster)) {
    if (!is.null(raw$strata) || !is.null(raw$cens_group)) {
      notes <- c(notes, "the standard errors treat the weights of the censoring model as known (not available with model strata or censoring groups)")
    } else {
      v2 <- tryCatch(.te_tv_var(raw, dsg, fin, vm, et, k), error = function(e) e)
      if (inherits(v2, "error")) {
        notes <- c(notes, paste0("the standard errors treat the weights of the censoring model as known (", conditionMessage(v2), ")"))
      } else {
        fin$vcov <- v2
        notes <- c(notes, "the standard errors include the estimation of the Cox models for the censoring time (and the entry time)")
      }
    }
  }
  any_tv <- any(vapply(sel, function(f) f != "constant", logical(1)))
  lr_df <- length(fin$coefficients) - length(base$coefficients); lr_all <- .sx_lr(fin$loglik, ll0, lr_df)$stat
  if (raw$kind == "fg") notes <- c(notes, paste0("the Fine-Gray log-likelihood is a weighted pseudo-likelihood: ", toupper(spec$criterion),
                                                  " and likelihood ratio tests are guides, not exact tests"))
  if (grid) notes <- c(notes, paste0("smooth forms change at ", length(cut), " quantiles of the event times instead of every event time ",
                                    "(more than max_rows subjects at risk, summed over the event times)"))
  # effects at chosen times and on a grid for plots
  tq <- sort(unique(times %||% .sx_signif(.sx_quantile(et, c(0.1, 0.25, 0.5, 0.75, 0.9), type = 1L), 2L)))
  eff <- .te_effects(fin, fin$vcov, dsg$map, term_of, tq, spec$level)
  # the curves for plots are not needed in bootstrap refits (keep = FALSE)
  curve <- if (keep) .te_effects(fin, fin$vcov, dsg$map, term_of, .sx_seq(min(et), max(et), 101L), spec$level) else NULL
  out <- list(label = label, cause = k, kind = raw$kind, n = raw$n, nevent = nev, term_of = term_of, screening = scr,
              screening_columns = if (is.null(zp)) NULL else zp$columns, global = if (is.null(zp)) NULL else zp$global,
              comparison = comp, selected = unlist(sel), final = list(coefficients = fin$coefficients, vcov = fin$vcov,
              vcov_model = vm, loglik = fin$loglik, loglik_constant = ll0, lr = lr_all, lr_df = lr_df,
              p = if (lr_df > 0) .sx_pchisq_upper(.sx_ew("pmax", lr_all, 0), lr_df) else NA_real_,
              robust = !is.null(cluster), map = dsg$map),
              effects = eff, curve = curve, times = tq, event_times = et, any_tv = any_tv, notes = notes,
              constant = list(coefficients = base$coefficients, vcov = base$vcov), grid = grid)
  if (keep) {
    out$resid <- if (is.null(zp)) NULL else zp$resid
    out$tv <- list(rows = u[c("start", "stop", "status", "w", "strata", "offset", "X")], ties = raw$ties, et = et, B = dsg$B, src = dsg$src)
  }
  out
}

# robust variance of the final Fine-Gray fit with the weights of the censoring (and entry) Cox models, from the core: the design at the
# event time t_j of column a is x[src[a]] * mult[a, j] (1 for the base columns, B(t_j) for the products of a time-varying form)
.te_tv_var <- function(raw, dsg, fin, vm, et, cause, infl = FALSE) {
  n <- raw$n; p0 <- ncol(raw$X); P <- length(fin$coefficients); m <- length(et)
  src <- integer(P); mult <- matrix(1, P, m)
  for (mp in dsg$map) {
    src[mp$col] <- mp$col - 1L
    if (length(mp$tv)) {
      Bm <- dsg$B[, mp$tv - p0, drop = FALSE]
      for (c in seq_along(mp$tv)) { src[mp$tv[c]] <- mp$col - 1L; mult[mp$tv[c], ] <- Bm[, c] }
    }
  }
  cl <- if (is.null(raw$cluster)) NULL else match(raw$cluster, unique(raw$cluster)) - 1L
  nc <- if (is.null(cl)) 0L else max(cl) + 1L
  pc <- ncol(raw$cens_z); pt <- if (is.null(raw$trunc_z)) 0L else ncol(raw$trunc_z)
  r <- .C(SX_fg_tv_var, as.integer(n), as.integer(p0), .rm(raw$X), as.double(raw$time), as.integer(raw$status),
          as.integer(!is.null(raw$entry)), if (is.null(raw$entry)) double(1) else as.double(raw$entry), as.integer(cause),
          as.integer(!is.null(raw$w)), if (is.null(raw$w)) double(1) else as.double(raw$w),
          as.integer(!is.null(raw$offset)), if (is.null(raw$offset)) double(1) else as.double(raw$offset),
          as.integer(pc), .rm(raw$cens_z), as.integer(pt), if (pt) .rm(raw$trunc_z) else double(1), as.integer(P), as.integer(src),
          as.integer(m), as.double(et), .rm(mult), as.double(fin$coefficients), .rm(vm), as.integer(!is.null(cl)),
          if (is.null(cl)) integer(1) else as.integer(cl), as.integer(nc), 50L, 1e-10, var = double(P * P), as.integer(infl), infl = double(if (infl) n * P else 1L),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "variance of the time-varying effects")
  out <- matrix(r$var, P, P, dimnames = dimnames(fin$vcov))
  if (infl) attr(out, "infl") <- matrix(r$infl, n, P, byrow = TRUE, dimnames = list(NULL, colnames(fin$vcov)))
  out
}

# log hazard ratio of every column at times tt: beta + gamma' B(t), with the delta-method interval
.te_effects <- function(fin, V, map, term_of, tt, level) {
  b <- fin$coefficients; z <- .zq(level); P <- length(b); nt <- length(tt)
  out <- lapply(map, function(m) {
    j <- m$col
    q <- length(m$tv)
    Bm <- if (q) m$basis$B(tt) else matrix(0, nt, 0L)
    r <- .C(SX_te_effect, as.integer(nt), as.integer(q), .rm(Bm), as.integer(P), as.double(b), .rm(V), as.integer(c(j, m$tv) - 1L),
            as.double(z), est = double(nt), se = double(nt), hr = double(nt), lower = double(nt), upper = double(nt), p = double(nt),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "time-varying effect")
    r$column <- if (is.null(names(b))) NA_character_ else as.character(names(b)[j])
    r$term <- as.character(term_of[j]); r$form <- as.character(m$form)
    r
  })
  # one data frame for all columns (one row per column and time)
  g <- function(f) unlist(lapply(out, `[[`, f), use.names = FALSE)
  .df(list(column = rep(vapply(out, `[[`, "", "column"), each = nt), term = rep(vapply(out, `[[`, "", "term"), each = nt),
           form = rep(vapply(out, `[[`, "", "form"), each = nt), time = rep(as.double(tt), length(out)),
           log_hr = g("est"), se = g("se"), hr = g("hr"), lower = g("lower"), upper = g("upper"), p = g("p")))
}

# ----------------------------------------------------------------------------------------------
# bootstrap of the whole procedure: screening, choice of the forms and final fit
# ----------------------------------------------------------------------------------------------
.te_bootstrap <- function(raw, spec, units, B, seed) {
  cl <- raw$cluster %||% seq_len(raw$n)
  ids <- unique(cl)
  rows_of <- split(seq_along(cl), match(cl, ids))
  draws <- .sx_resample(length(ids), B, seed)
  res <- lapply(seq_len(B), function(b) {
    pick <- draws[b, ]
    rows <- unlist(rows_of[pick], use.names = FALSE)
    rb <- raw
    rb$time <- raw$time[rows]; rb$status <- raw$status[rows]; rb$X <- raw$X[rows, , drop = FALSE]
    rb$entry <- if (is.null(raw$entry)) NULL else raw$entry[rows]
    rb$w <- if (is.null(raw$w)) NULL else raw$w[rows]
    rb$strata <- if (is.null(raw$strata)) NULL else raw$strata[rows]
    rb$offset <- if (is.null(raw$offset)) NULL else raw$offset[rows]
    rb$offsets <- if (is.null(raw$offsets)) NULL else lapply(raw$offsets, function(v) if (is.null(v)) NULL else v[rows])
    rb$cens_group <- if (is.null(raw$cens_group)) NULL else raw$cens_group[rows]
    rb$cens_z <- if (is.null(raw$cens_z)) NULL else raw$cens_z[rows, , drop = FALSE]
    rb$trunc_z <- if (is.null(raw$trunc_z)) NULL else raw$trunc_z[rows, , drop = FALSE]
    rb$cluster <- if (is.null(raw$cluster)) NULL else rep(seq_along(pick), lengths(rows_of[pick]))
    rb$n <- length(rows)
    lapply(seq_along(units), function(q) {
      r <- tryCatch(.te_unit(rb, raw$units[q], spec, times = units[[q]]$times, keep = FALSE), error = function(e) NULL)
      if (is.null(r)) return(NULL)
      list(selected = r$selected, effects = r$effects)
    })
  })
  z <- .sx_upper_prob(spec$level)
  lapply(seq_along(units), function(q) {
    rr <- Filter(Negate(is.null), lapply(res, `[[`, q))
    nb <- length(rr)
    if (nb < max(10L, B / 2)) return(list(B = B, ok = nb, freq = NULL, ci = NULL))
    terms <- names(units[[q]]$selected)
    forms <- unique(unlist(lapply(rr, `[[`, "selected")))
    freq <- do.call(rbind, lapply(terms, function(tm) {
      s <- vapply(rr, function(r) r$selected[[tm]], character(1))
      data.frame(term = tm, form = forms, share = vapply(forms, function(f) .sx_reduce("mean", as.double(s == f)), numeric(1)),
                 stringsAsFactors = FALSE)
    }))
    freq <- freq[freq$share > 0, , drop = FALSE]
    e0 <- units[[q]]$effects
    key <- paste(e0$column, e0$time)
    L <- vapply(rr, function(r) r$effects$log_hr[match(key, paste(r$effects$column, r$effects$time))], numeric(nrow(e0)))
    L <- matrix(L, nrow = nrow(e0))
    ci <- data.frame(column = e0$column, time = e0$time,
                     lower = .sx_ew("exp", apply(L, 1L, .sx_quantile, probs = .sx_ew("complement", z))),
                     upper = .sx_ew("exp", apply(L, 1L, .sx_quantile, probs = z)), stringsAsFactors = FALSE)
    list(B = B, ok = nb, freq = freq, ci = ci)
  })
}

# ----------------------------------------------------------------------------------------------
# reading the result
# ----------------------------------------------------------------------------------------------
.te_ratio_name <- function(kind) switch(kind, cox = "HR", csc = "cause-specific HR", fg = "sHR")

.te_pretty <- function(x, s) .pretty_terms(s, x@fit@xlevels)

# one sentence per time-varying column
.te_reading <- function(x, u) {
  rn <- .te_ratio_name(x@kind)
  out <- character(0)
  for (m in u$final$map) {
    if (!length(m$tv)) next
    col <- names(u$final$coefficients)[m$col]
    e <- u$effects[u$effects$column == col, , drop = FALSE]
    cv <- u$curve[u$curve$column == col, , drop = FALSE]
    first <- e[1L, ]; last <- e[nrow(e), ]
    clear <- function(r) r$lower > 1 || r$upper < 1          # interval excludes 1
    shape <- if (sign(first$log_hr) != sign(last$log_hr) && clear(first) && clear(last)) {
      inr <- cv[cv$time >= first$time & cv$time <= last$time, , drop = FALSE]
      sg <- sign(inr$log_hr); cross <- which(sg[-length(sg)] != sg[-1L])
      paste0("changes direction (from ", if (first$log_hr > 0) "above" else "below", " 1 to ", if (last$log_hr > 0) "above" else "below",
             " 1)", if (length(cross)) paste0(" near t = ", format(signif(inr$time[cross[1L] + 1L], 2L))) else "")
    } else if (.sx_ew("absdiff", last$log_hr, first$log_hr) < 0.05) "hardly changes between these times"
      else if (.sx_ew("absdiff", last$log_hr, 0) < .sx_ew("absdiff", first$log_hr, 0)) "moves towards 1 (the effect weakens)"
      else "moves away from 1 (the effect strengthens)"
    out <- c(out, paste0("- ", .te_pretty(x, col), " (", m$basis$label, "): ", rn, " ", .num(first$hr, 2L), " (", .ci_text(first$lower, first$upper),
                         ") at t = ", format(first$time), ", ", .num(last$hr, 2L), " (", .ci_text(last$lower, last$upper), ") at t = ",
                         format(last$time), "; the ", rn, " ", shape, "."))
  }
  out
}

.te_lines <- function(x, detail = FALSE) {
  rn <- .te_ratio_name(x@kind)
  lv <- .pct(x@level)
  head <- switch(x@kind, cox = "Cox model", csc = "cause-specific Cox model", fg = "Fine-Gray model")
  s <- x@settings
  out <- c(paste0("Time-varying effects in a ", head),
           paste0("  Screening: ", if (x@kind == "fg") "Zhou-Fine-Laird" else "Grambsch-Therneau", " score test per term (time scale ",
                  s$transform, "), ",
                  switch(s$screen, holm = paste0("Holm-adjusted p < ", s$alpha), unadjusted = paste0("p < ", s$alpha),
                         all = "every term considered")),
           paste0("  Forms compared: ", paste(x@forms, collapse = ", "), "; chosen by ", toupper(s$criterion)), "")
  for (u in x@units) {
    if (length(x@units) > 1L) out <- c(out, paste0("== ", .te_title(u$label), " =="))
    sc <- u$screening
    tab <- data.frame(term = .te_pretty(x, sc$term), `chi-square` = .num(sc$chisq, 2L), df = sc$df, p = .pval(sc$p),
                      `p (Holm)` = .pval(sc$p_holm), considered = ifelse(sc$considered, "yes", "no"), check.names = FALSE)
    out <- c(out, paste0("Test of a constant effect (", u$nevent, " events)"), .table_lines(tab))
    if (!is.null(u$global)) out <- c(out, paste0("  global: chi-square ", .num(u$global[["chisq"]], 2L), " on ", u$global[["df"]], " df, p ",
                                                 .pval(u$global[["p"]])))
    cmp <- u$comparison[u$comparison$term %in% names(u$selected)[u$selected != "constant"] |
                          (detail & u$comparison$term %in% u$screening$term[u$screening$considered]), , drop = FALSE]
    if (nrow(cmp)) {
      ct <- data.frame(term = .te_pretty(x, cmp$term), form = cmp$label, `log-lik` = .num(cmp$loglik, 2L),
                       par = cmp$k, LR = .num(cmp$lr, 2L), p = .pval(cmp$p_lr), d = .num(cmp$delta, 1L),
                       chosen = ifelse(cmp$chosen, "<-", ""), check.names = FALSE)
      names(ct)[7L] <- paste0("d", toupper(s$criterion))
      out <- c(out, "", "Comparison of forms (LR: against a constant effect)", .table_lines(ct))
    }
    chosen <- u$selected[u$selected != "constant"]
    out <- c(out, "", if (length(chosen)) paste0("Chosen: ", paste(paste0(.te_pretty(x, names(chosen)), " = ", chosen), collapse = "; "))
                      else "Chosen: every effect constant (proportional hazards kept).")
    if (u$any_tv) {
      out <- c(out, paste0("Final model: likelihood ratio test of all time-varying terms ", .num(u$final$lr, 2L), " on ", u$final$lr_df,
                           " df, p ", .pval(u$final$p), if (u$final$robust) "; robust standard errors" else ""))
      e <- u$effects[u$effects$form != "constant", , drop = FALSE]
      if (!is.null(x@bootstrap) && !is.null(x@bootstrap[[match(u$label, names(x@units))]]$ci)) {
        bc <- x@bootstrap[[match(u$label, names(x@units))]]$ci
        i <- match(paste(e$column, e$time), paste(bc$column, bc$time))
        e$blo <- bc$lower[i]; e$bhi <- bc$upper[i]
      }
      et <- data.frame(term = .te_pretty(x, e$column), time = format(e$time), ratio = .num(e$hr, 2L),
                       ci = .ci_text(e$lower, e$upper), p = .pval(e$p), check.names = FALSE)
      names(et)[3:4] <- c(rn, paste0(lv, " CI"))
      if (!is.null(e$blo)) et[[paste0("bootstrap ", lv, " CI")]] <- .ci_text(e$blo, e$bhi)
      out <- c(out, "", paste0(rn, " over time"), .table_lines(et), "", "Reading:", .te_reading(x, u))
    }
    const <- u$effects[u$effects$form == "constant" & !duplicated(u$effects$column), , drop = FALSE]
    if (detail && nrow(const)) {
      ct <- data.frame(term = .te_pretty(x, const$column), ratio = .num(const$hr, 2L), ci = .ci_text(const$lower, const$upper),
                       p = .pval(const$p), check.names = FALSE)
      names(ct)[2:3] <- c(rn, paste0(lv, " CI"))
      out <- c(out, "", "Constant effects in the final model", .table_lines(ct))
    }
    if (!is.null(x@bootstrap)) {
      bt <- x@bootstrap[[match(u$label, names(x@units))]]
      if (!is.null(bt$freq)) {
        fq <- bt$freq[bt$freq$term %in% u$screening$term, , drop = FALSE]
        fq <- fq[order(match(fq$term, u$screening$term), -fq$share), , drop = FALSE]
        ft <- data.frame(term = .te_pretty(x, fq$term), form = fq$form, `chosen in` = paste0(.sx_round(.sx_pct(fq$share)), "%"), check.names = FALSE)
        out <- c(out, "", paste0("Stability of the choice (", bt$ok, " of ", bt$B, " bootstrap samples)"), .table_lines(ft))
        top <- tapply(fq$share, fq$term, max)
        tvs <- names(u$selected)[u$selected != "constant"]
        unst <- intersect(names(top)[top < 0.5], tvs)
        cst <- vapply(tvs, function(tm) .sx_reduce("sum", fq$share[fq$term == tm & fq$form != "constant"]), numeric(1))
        if (length(tvs)) out <- c(out, paste0("  Share of the samples with a time-varying effect: ",
                                              paste0(.te_pretty(x, tvs), " ", .sx_round(.sx_pct(cst)), "%", collapse = ", "), "."))
        if (length(unst)) out <- c(out, paste0("  The form is not well determined for ", paste(.te_pretty(x, unst), collapse = ", "),
                                               " (no form chosen in half of the samples): report the hazard ratios at a few times, ",
                                               "with the bootstrap intervals, rather than the form."))
      } else out <- c(out, "", paste0("Bootstrap: only ", bt$ok, " of ", bt$B, " samples could be analysed; no stability results"))
    }
    if (length(u$notes)) out <- c(out, "", paste0("Note: ", u$notes))
    out <- c(out, "")
  }
  out <- c(out, "Cautions:",
           "- The forms were chosen from the same data; the intervals of the final model do not include that choice.",
           if (is.null(x@bootstrap)) "  Use bootstrap = 200 for intervals and a stability check that include it." else
             "  The bootstrap intervals include the screening and the choice of the forms.",
           "- A non-significant test is not proof of proportional hazards; with few events the test has little power.",
           "- Judge the size of the change on plot(x), not only the p-values.")
  c(out, "", .method_lines(.method_keys(x)))
}

.te_title <- function(s) paste0(toupper(substr(s, 1L, 1L)), substr(s, 2L, nchar(s)))

S7::method(print, TimeEffects) <- function(x, ...) { cat(.te_lines(x, detail = FALSE), sep = "\n"); invisible(x) }
S7::method(summary, TimeEffects) <- function(object, ...) { cat(.te_lines(object, detail = TRUE), sep = "\n"); invisible(object) }

S7::method(as.data.frame, TimeEffects) <- function(x, row.names = NULL, optional = FALSE, what = c("effects", "screening", "forms", "coefficients", "stability"), ...) {
  what <- match.arg(what)
  pick <- function(u) switch(what,
    effects = u$effects,
    screening = u$screening,
    forms = u$comparison[, c("term", "form", "label", "loglik", "k", "ic", "delta", "lr", "lr_df", "p_lr", "converged", "chosen")],
    coefficients = {
      b <- u$final$coefficients; se <- .sx_se(u$final$vcov); w <- .sx_wald(b, se, 0.95, FALSE)
      data.frame(term = names(b), estimate = unname(b), se = unname(se), z = w$z, p = w$p, stringsAsFactors = FALSE)
    },
    stability = {
      if (is.null(x@bootstrap)) stop("no bootstrap: use time_effects(..., bootstrap = 200)", call. = FALSE)
      x@bootstrap[[match(u$label, names(x@units))]]$freq
    })
  out <- do.call(rbind, lapply(x@units, function(u) {
    d <- pick(u)
    if (is.null(d) || !nrow(d)) return(NULL)
    if (length(x@units) > 1L) d <- cbind(cause = u$cause, d)
    d
  }))
  rownames(out) <- NULL
  out
}

# the range of the axis of a figure on the log scale, widened by half for the residuals: the curve and its band over the central 95% of the event times
# (a form in log(t) is unbounded near time 0), the constant effect and no effect
.te_log_range <- function(u, cv, b0) {
  mid <- .sx_quantile(u$event_times, c(0.025, 0.975), type = 1L)
  k <- cv$time >= mid[1L] & cv$time <= mid[2L]
  lr <- range(c(.sx_ew("log", c(cv$lower[k], cv$upper[k])), b0, 0), finite = TRUE)
  lr + c(-0.5, 0.5) * max(diff(lr), 0.1)
}

# a step form is drawn as steps: the corners of the right-continuous functions in the columns of d
.te_stairs <- function(m, d) {
  if (!length(m$tv) || is.null(m$basis$breaks) || nrow(d) < 2L) return(d)
  i <- rep(seq_len(nrow(d)), each = 2L)
  out <- d[i[-length(i)], , drop = FALSE]
  out$x <- d$x[i[-1L]]
  rownames(out) <- NULL
  out
}

S7::method(plot, TimeEffects) <- function(x, term = NULL, cause = NULL, residuals = TRUE, scale = c("ratio", "log"),
                                          col = "#0072B2", lwd = 2, interval = TRUE, reference = TRUE, legend = TRUE, rug = TRUE,
                                          title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  scale <- match.arg(scale)
  us <- x@units
  if (!is.null(cause)) {
    us <- us[vapply(us, function(u) identical(as.integer(u$cause), as.integer(cause)), logical(1))]
    if (!length(us)) stop("cause ", cause, " is not in the result", call. = FALSE)
  }
  panels <- list()
  for (u in us) {
    cols <- vapply(u$final$map, function(m) names(u$final$coefficients)[m$col], character(1))
    tv <- vapply(u$final$map, function(m) length(m$tv) > 0L, logical(1))
    want <- if (is.null(term)) cols[tv] else cols[cols %in% term | u$term_of %in% term]
    if (!is.null(term) && !length(want)) stop("term not in the model: ", paste(term, collapse = ", "), call. = FALSE)
    for (cn in want) panels[[length(panels) + 1L]] <- list(u = u, col = cn)
  }
  if (!length(panels)) {
    message("every effect is constant; plotting the scaled Schoenfeld residuals of the terms instead")
    for (u in us) for (cn in names(u$constant$coefficients)) panels[[length(panels) + 1L]] <- list(u = u, col = cn)
  }
  np <- length(panels)
  rn <- .te_ratio_name(x@kind)
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Time-varying effect (", if (scale == "ratio") rn else paste0("log ", rn), ") with its chosen form",
                                                      if (interval) ", pointwise band" else ""),
                          xlab = "Time", ylab = if (scale == "ratio") rn else paste0("log ", rn)), title, subtitle, xlab, ylab, caption)
  leg <- if (isTRUE(legend)) c("chosen form", if (reference) "constant (PH) fit", if (residuals) "scaled Schoenfeld residuals") else NULL
  op <- graphics::par(mfrow = if (np == 1L) c(1L, 1L) else c(ceiling(np / min(np, 2L)), min(np, 2L)), mar = c(4, 4.2, 2.6, 1))
  os <- options(scipen = 10)                                  # ratios on the axis in full, not as 5e-01
  on.exit({ graphics::par(op); options(os) })
  .sx_outer_open(lb, leg)
  name_of <- function(pn) {
    m <- pn$u$final$map[[match(pn$col, names(pn$u$final$coefficients))]]
    paste0(.te_pretty(x, pn$col), ": ", if (length(m$tv)) m$basis$label else "constant", if (length(x@units) > 1L) paste0(" (", pn$u$label, ")") else "")
  }
  heads <- .sx_wrap_label(vapply(panels, name_of, character(1)), max(22L, as.integer(graphics::par("pin")[1L] * 13)))
  graphics::par(mar = c(4, 4.2, 1 + 1.1 * max(lengths(strsplit(heads, "\n", fixed = TRUE))), 1))
  for (i in seq_along(panels)) {
    pn <- panels[[i]]; u <- pn$u; cn <- pn$col
    cv <- u$curve[u$curve$column == cn, , drop = FALSE]
    f <- if (scale == "ratio") identity else function(v) .sx_ew("log", v)
    tr <- if (scale == "ratio") function(v) .sx_ew("exp", v) else identity
    y <- f(cv$hr); lo <- f(cv$lower); hi <- f(cv$upper)
    rs <- u$resid
    pts <- NULL
    if (residuals && !is.null(rs) && cn %in% colnames(rs$y)) {
      ry <- rs$y[, cn]; rt <- rs$time
      keep <- is.finite(ry) & rt >= min(cv$time) & rt <= max(cv$time)
      pts <- list(t = rt[keep], y = ry[keep])
      if (length(pts$t) > 1000L) { s <- seq(1L, length(pts$t), length.out = 1000L); pts <- list(t = pts$t[s], y = pts$y[s]) }
    }
    # the range of the curve and its band, widened by half on the log scale; residuals outside it are clipped
    lr <- .te_log_range(u, cv, u$constant$coefficients[[cn]])
    yl <- if (scale == "ratio") .sx_ew("exp", lr) else lr
    .sx_canvas(list(...), cv$time, y, type = "n", ylim = yl, log = if (scale == "ratio") "y" else "", xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (is.null(lb$ylab)) "" else lb$ylab)
    if (!is.null(pts)) graphics::points(pts$t, if (scale == "ratio") .sx_ew("exp", pts$y) else pts$y, pch = 16, cex = 0.4, col = "grey75")
    st <- .te_stairs(u$final$map[[match(cn, names(u$final$coefficients))]], data.frame(x = cv$time, y = y, lo = lo, hi = hi))
    if (interval) graphics::polygon(c(st$x, rev(st$x)), c(st$lo, rev(st$hi)), col = grDevices::adjustcolor(col, 0.2), border = NA)
    graphics::lines(st$x, st$y, lwd = lwd, col = col)
    b0 <- u$constant$coefficients[[cn]]
    if (reference) { graphics::abline(h = tr(0), lty = 3, col = "grey40"); graphics::abline(h = tr(b0), lty = 2, col = "grey30") }
    m <- u$final$map[[match(cn, names(u$final$coefficients))]]
    graphics::title(heads[i], cex.main = 0.9, font.main = 1)
    if (rug) graphics::rug(u$event_times, col = "grey60", ticksize = 0.02)
  }
  .sx_outer_close(lb, leg, 0.8, lty = c(1, if (reference) 2, if (residuals) NA), pch = c(NA, if (reference) NA, if (residuals) 16),
                  col = c(col, if (reference) "grey30", if (residuals) "grey75"))
  invisible(x)
}


# predictions with the time-varying effects: survival (cox), cumulative incidence (fg, csc)
S7::method(predict, TimeEffects) <- function(object, newdata = NULL, times, cause = NULL, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "time_effects()", NULL, "type")
  .refuse_rmtl_type(list(...), "time_effects()")
  if (missing(times)) stop("times are needed", call. = FALSE)
  fit <- object@fit
  if (object@kind == "csc") {
    if (is.null(cause)) cause <- 1L
    if (length(cause) != 1L || !cause %in% seq_len(fit@K)) stop("cause must be one of 1 to ", fit@K, call. = FALSE)
  } else .sx_check_cause(if (object@kind == "fg") fit@cause else "single", cause, "predict()")   # a Fine-Gray model predicts its own cause
  Xn <- .te_centred(fit@X, .sx_newX(fit, newdata))
  sn <- .sx_newstrata(fit, newdata)
  # offsets of the new rows (P1: the variables must be in newdata); one vector, or one per cause for csc
  on <- function(u) if (object@kind == "csc") (if (.csc_has_offset(fit)) .csc_offset(fit, u$cause, newdata) else NULL) else .sx_newoffset(fit, newdata)
  haz <- function(u) {                               # hazard increments: rows of newdata x event times
    tv <- u$tv
    b <- u$final$coefficients
    bh <- .te_baseline(tv, b)
    tj <- sort(unique(bh$time))
    nb <- ncol(fit@X)
    nr <- nrow(Xn); m <- length(tj)
    LP <- matrix(.sx_linpred(Xn, b[seq_len(nb)]), nr, m)         # x'b + sum of x_j B_j(t)'b_j (C++ core)
    for (mp in u$final$map) if (length(mp$tv)) {
      g <- .sx_linpred(tv$B[match(tj, tv$et), mp$tv - nb, drop = FALSE], b[mp$tv])                 # B_j(t)'b_j at the grid times
      LP <- .sx_ew("add", LP, .sx_ew("mul", matrix(Xn[, mp$col], nr, m), rep(g, each = nr)))
    }
    o <- on(u)
    if (!is.null(o)) LP <- .sx_ew("add", LP, matrix(o, nr, m))
    st <- if (is.null(sn)) rep(0L, nr) else sn
    list(t = tj, dH = .sx_hazard_inc(bh, st, tj, LP))
  }
  # survival or cumulative incidence at `times` from the hazard increments (C++ core)
  cum <- function(mode, tj, dHs, cause0 = 0L) {
    nr <- nrow(Xn); m <- length(tj); K <- length(dHs)
    dH <- unlist(lapply(dHs, .rm))
    r <- .C(SX_cum_predict, as.integer(mode), as.integer(nr), as.integer(m), as.double(tj), as.integer(K), as.double(dH),
            as.integer(cause0), as.integer(S7::prop_exists(fit, "product_limit") && isTRUE(fit@product_limit)), length(times), as.double(times), out = double(nr * length(times)),
            capped = integer(nr), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "prediction")
    if (mode == 2L) .sx_warn_capped(r$capped)
    .matrix_rm(r$out, nr, length(times))
  }
  out <- switch(object@kind,
    cox = { h <- haz(object@units[[1L]]); cum(0L, h$t, list(h$dH)) },
    fg = { h <- haz(object@units[[1L]]); cum(1L, h$t, list(h$dH)) },
    csc = {
      hs <- lapply(object@units, haz)
      tj <- sort(unique(unlist(lapply(hs, `[[`, "t"))))
      dk <- lapply(hs, function(h) { M <- matrix(0, nrow(Xn), length(tj)); M[, match(h$t, tj)] <- h$dH; M })
      k <- match(as.integer(cause), vapply(object@units, `[[`, integer(1), "cause"))
      if (is.na(k)) stop("cause ", cause, " is not in the model", call. = FALSE)
      cum(2L, tj, dk, k - 1L)
    })
  dimnames(out) <- list(NULL, paste0("t=", times))
  out
}

# ----------------------------------------------------------------------------------------------
# report(): one self-contained HTML file
# ----------------------------------------------------------------------------------------------
S7::method(report, TimeEffects) <- function(x, file = NULL, width = 7, height = 5, ...) {
  .sx_check_args()
  file <- .rp_file(file, width, height)
  esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
  img <- function(u, cn) {
    tf <- tempfile(fileext = ".png")
    grDevices::png(tf, width = width, height = height, units = "in", res = 110)
    ok <- tryCatch({ plot(x, term = cn, cause = if (length(x@units) > 1L) u$cause else NULL); TRUE }, error = function(e) FALSE)
    grDevices::dev.off()
    if (!ok || !file.exists(tf)) return("")
    on.exit(unlink(tf))
    paste0("<img alt='", esc(cn), "' src='data:image/png;base64,", .b64(readBin(tf, "raw", file.info(tf)$size)), "'/>")
  }
  rn <- .te_ratio_name(x@kind)
  s <- x@settings
  figs <- unlist(lapply(x@units, function(u) {
    cols <- vapply(u$final$map, function(m) if (length(m$tv)) names(u$final$coefficients)[m$col] else NA_character_, character(1))
    vapply(cols[!is.na(cols)], function(cn) img(u, cn), character(1))
  }))
  tables <- unlist(lapply(x@units, function(u) {
    sc <- u$screening
    cmp <- u$comparison
    e <- u$effects
    c(if (length(x@units) > 1L) paste0("<h3>", esc(.te_title(u$label)), "</h3>"),
      "<h4>Test of a constant effect</h4>",
      .html_table(data.frame(term = .te_pretty(x, sc$term), `chi-square` = .num(sc$chisq, 2L), df = sc$df, p = .pval(sc$p),
                             `p (Holm)` = .pval(sc$p_holm), considered = ifelse(sc$considered, "yes", "no"), check.names = FALSE)),
      "<h4>Comparison of forms</h4>",
      .html_table(data.frame(term = .te_pretty(x, cmp$term), form = cmp$label, `log-likelihood` = .num(cmp$loglik, 2L),
                             parameters = cmp$k, `LR vs constant` = .num(cmp$lr, 2L), p = .pval(cmp$p_lr),
                             delta = .num(cmp$delta, 1L), chosen = ifelse(cmp$chosen, "yes", ""), check.names = FALSE)),
      paste0("<h4>", rn, " at chosen times (final model)</h4>"),
      .html_table(data.frame(term = .te_pretty(x, e$column), form = e$form, time = format(e$time), ratio = .num(e$hr, 3L),
                             lower = .num(e$lower, 3L), upper = .num(e$upper, 3L), p = .pval(e$p), check.names = FALSE)))
  }))
  methods <- paste0(
    if (x@kind == "fg") paste0("<p>For every term the proportional subdistribution hazards assumption was tested with the score test of ",
                               "Zhou, Fine and Laird (2013) ")
    else "<p>For every term the proportional hazards assumption was tested with the score test of Grambsch and Therneau (1994) ",
    "(time scale: ", s$transform, "), ",
    switch(s$screen, holm = paste0("and terms with a Holm (1979) adjusted p-value below ", s$alpha, " were considered for a time-varying effect. "),
           unadjusted = paste0("and terms with a p-value below ", s$alpha, " were considered for a time-varying effect. "),
           all = "and every term was considered for a time-varying effect. "),
    "For each such term the log hazard ratio was modelled as beta + gamma'B(t) with the forms ", paste(x@forms, collapse = ", "),
    " (log-linear: B(t) = log(t / median event time); step: an indicator of t after a change point chosen by profile likelihood among ",
    "the 20th to 80th percentiles of the event times, counted as one extra parameter; spline: a natural cubic spline in log t ",
    "with ", s$df, " degrees of freedom, as in Hess (1994)), each fitted by partial likelihood with the form evaluated at ",
    if (any(vapply(x@units, function(u) isTRUE(u$grid), NA))) "quantiles of the event times" else "every event time", " (Therneau and Grambsch 2000, Chapter 6), and the form with the smallest ", toupper(s$criterion), " was chosen ",
    if (s$criterion == "aic") "(Akaike 1974)" else "(Schwarz 1978)", ". The final model contains all chosen forms together. ",
    if (x@kind == "fg") "For the Fine-Gray model the same was done on the weighted counting-process data of Geskus (2011), with robust standard errors (Lin and Wei 1989). " else "",
    if (!is.null(x@bootstrap)) paste0("The whole procedure was repeated in ", x@bootstrap[[1L]]$B, " bootstrap samples of the subjects (Efron and Tibshirani 1993); ",
                                     "the percentile intervals and the frequencies with which each form was chosen include the screening and the choice. ") else "",
    "</p>")
  refs <- .scan_refs(.method_keys(x))
  code <- paste(deparse(x@model_call), collapse = "\n")
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX time-varying effects</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}",
            "table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right}",
            "th:first-child,td:first-child{text-align:left}pre{background:#f6f6f6;padding:1em;overflow-x:auto}",
            "img{max-width:100%}.note{background:#fff8e1;padding:.6em 1em;border-left:4px solid #f0b400}</style></head><body>",
            "<h1>Time-varying effects</h1>", paste0("<p>SurvX ", as.character(utils::packageVersion("SurvX")), ", ", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>"),
            "<h2>Summary</h2>", paste0("<pre>", esc(paste(.te_lines(x, detail = TRUE), collapse = "\n")), "</pre>"),
            "<h2>Tables</h2>", tables,
            if (length(figs)) c("<h2>Figures</h2>", "<p>Solid line and band: the chosen form with its pointwise confidence band; dashed: the constant (proportional hazards) fit; grey points: scaled Schoenfeld residuals.</p>", figs),
            "<h2>Methods</h2>", methods,
            paste0("<div class='note'><p><b>Cautions.</b> The forms were chosen from the same data, so the model-based intervals do not include that choice",
                   if (is.null(x@bootstrap)) "; rerun with <code>bootstrap = 200</code> for intervals and a stability check that do." else
                     "; the bootstrap intervals and selection frequencies do.",
                   " A non-significant test is not evidence of proportional hazards when there are few events.</p></div>"),
            "<h2>Code</h2>", paste0("<pre>", esc(code), "</pre>"),
            "<h2>References</h2>", paste0("<p>", esc(refs), "</p>"),
            "</body></html>")
  writeLines(html, file, useBytes = TRUE)
  .rp_done(file)
}
