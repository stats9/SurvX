# Lower predictive bounds for the time to an event: layout and calls of the core (sc_lpb_calibrate, sc_lpb_bounds,
# survcore/lpb.hpp); no numerical computation in R. Farina, Tchetgen Tchetgen and Kuchibhotla (2026); Ezzatabadipour and Delino
# (submitted), sec. 2-3.

SurvXPredictiveBound <- S7::new_class("SurvXPredictiveBound", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    fit = S7::class_any,             # the model of the cumulative incidence F1(t | x), fitted to the training data
    part = S7::class_any,            # list(fit, cause, label): the curve used
    grid = S7::class_numeric,        # time grid of the calibration (0, the observed times up to the horizon, the horizon)
    beta = S7::class_numeric,        # levels of the nested bounds
    mean_ipcw = S7::class_numeric,   # mean of W at each level
    mean_aipcw = S7::class_numeric,  # mean of U at each level
    coverage_cor = S7::class_numeric,# mean of 1 - F1(L_beta(X) | X) at each level
    method = S7::class_character,
    beta_hat = S7::class_numeric,    # calibrated level of the chosen method
    beta_all = S7::class_numeric,    # calibrated levels of "ipcw", "aipcw", "cor"
    alpha = S7::class_numeric,
    horizon = S7::class_numeric,
    cause = S7::class_integer,
    n = S7::class_integer,           # calibration subjects
    n_event = S7::class_integer,     # events of the cause of interest among them
    n_censored = S7::class_integer,
    survival_source = S7::class_character,
    censoring_source = S7::class_character,
    incidence_source = S7::class_any,# label of the outcome model given as incidence, or NULL: the curve of the bounds
    bound = S7::class_numeric,
    split_n = S7::class_any))     # training and calibration sizes when the function split the data, else NULL      # lower bound of every calibration subject at beta_hat

.pb_refuse <- function(fit) {
  has <- function(nm) S7::prop_exists(fit, nm) && !is.null(S7::prop(fit, nm))
  why <- c(if (has("entry")) "delayed entry", if (has("weights")) "case weights", if (has("strata")) "strata",
           if (has("cluster")) "clusters")
  if (length(why))
    stop("predictive_bound() is defined for independent subjects followed from time 0 (Farina et al. 2026); the model has ",
         paste(why, collapse = ", "), ". Fit the model without it, or use another way to quantify the uncertainty of a prediction", call. = FALSE)
}

# the causes that the model holds; a model without cumulative incidences is refused by name
.pb_parts <- function(fit) tryCatch(.coherent_parts(fit, ""), error = function(e)
    stop(gsub("cif_coherent()", "predictive_bound()", conditionMessage(e), fixed = TRUE), call. = FALSE))

# cumulative incidences of the causes that the model holds on the grid
.pb_curves <- function(parts, cause, d, grid) {
  main <- Filter(function(p) p$cause == cause, parts)
  if (!length(main)) stop("the model holds no cumulative incidence of cause ", cause, call. = FALSE)
  own <- match(TRUE, vapply(parts, function(p) p$cause == cause, NA))
  curves <- lapply(parts, .coherent_curve, d, grid)       # every cause once: the others are needed for the all-cause survival function
  list(parts = parts, main = main[[1L]], F1 = curves[[own]], curves = curves)
}

.pb_survival <- function(cur, survival, d, grid, competing) {
  if (!is.null(survival)) {
    if (S7::S7_inherits(survival, CoxFit) || S7::S7_inherits(survival, ParSurvFit)) {
      .pb_refuse(survival)
      S <- stats::predict(survival, d, times = grid, type = "survival")
      return(list(S = matrix(as.double(S), nrow(d), length(grid)), source = paste0("survival model: ", sub("^SurvX::", "", class(survival)[1L]))))
    }
    stop("survival = takes a model of the all-cause survival function fitted by cox() or parsurv(); an object of class '",
         sub("^SurvX::", "", class(survival)[1L]), "' is not one", call. = FALSE)
  }
  if (length(cur$parts) > 1L) {
    M <- do.call(cbind, lapply(cur$curves, as.double))
    tot <- .sx_cumsum_rows(M)[, ncol(M)]
    S <- .sx_ew("sub", 1, tot)
    # incidences that add up to slightly more than 1 (rounding of the model) are tolerated and the survival set to a small positive value
    if (any(.sx_cmp("lt", S, -1e-3)))
      stop("the model gives cumulative incidences that add up to more than 1 for some subjects (by more than 0.001): the survival function is not defined. Give survival = (a cox() model of the time to any event)", call. = FALSE)
    return(list(S = matrix(.sx_ew("pmax", S, 1e-8), nrow(d), length(grid)), source = "one minus the sum of the cumulative incidences of the model"))
  }
  if (competing)
    stop("the calibration data have events of other causes and the model holds only cause ", cur$main$cause,
         ": give the all-cause survival function as survival = (a cox() model of the time to any event)", call. = FALSE)
  # the floor as above: an incidence of 1 leaves no survival
  list(S = matrix(.sx_ew("pmax", .sx_ew("sub", 1, as.double(cur$F1)), 1e-8), nrow(d), length(grid)), source = "one minus the cumulative incidence (one event type)")
}

# the outcome model of the calibration when it is not the model of the bounds: a model of the population of the calibration data
.pb_incidence <- function(incidence, cause, d, grid, tm, st) {
  if (!S7::S7_inherits(incidence))
    stop("incidence must be a model of the cumulative incidence fitted by csc(), fg(), directcif(), rforest() or fg_path(); an object of class '",
         class(incidence)[1L], "' is not one", call. = FALSE)
  .pb_refuse(incidence)
  parts <- .pb_parts(incidence)
  if (!any(vapply(parts, function(p) p$cause == cause, NA)))
    stop("the model given as incidence holds no cumulative incidence of cause ", cause, call. = FALSE)
  s <- if (S7::prop_exists(incidence, "status")) incidence@status else NULL
  if (length(s) == length(tm) && identical(as.double(incidence@time), as.double(tm)) && identical(as.integer(s), as.integer(st)))
    warning("data holds the subjects that the model given as incidence was fitted to: fit it to other subjects of the same population", call. = FALSE)
  cur <- .pb_curves(parts, cause, d, grid)
  if (anyNA(cur$F1)) stop("the model given as incidence gave missing predictions for data", call. = FALSE)
  cur
}

# survival function of the censoring time on the grid: Kaplan-Meier of the training rows of the model, or a model given
.pb_censoring <- function(censoring, fit, d, grid) {
  if (is.null(censoring) || identical(censoring, "km")) {
    st <- if (S7::prop_exists(fit, "status")) fit@status else NULL
    if (is.null(st)) stop("censoring = \"km\" needs the training rows of the model; give censoring = a cox() model of the censoring time", call. = FALSE)
    tr <- data.frame(time = as.double(fit@time), cens = as.integer(.sx_cmp("eq", as.double(st), 0)))
    k <- km(Event(time, cens) ~ 1, data = tr)
    cv <- k@curves[[1L]]
    G <- .step_at(cv$time, cv$surv, grid, 1)
    return(list(G = matrix(rep(G, each = nrow(d)), nrow(d), length(grid)), source = "Kaplan-Meier of the censoring times of the training data"))
  }
  if (S7::S7_inherits(censoring, CoxFit)) {
    .pb_refuse(censoring)
    G <- stats::predict(censoring, d, times = grid, type = "survival")
    return(list(G = matrix(as.double(G), nrow(d), length(grid)), source = "Cox model of the censoring time"))
  }
  stop("censoring must be \"km\" or a cox() model of the censoring time (status 0 as the event)", call. = FALSE)
}

#' Lower predictive bound for the time to an event
#'
#' @description
#' For each subject, a time below which the event does not happen with probability at least \eqn{1-\alpha}{1 - alpha},
#' calibrated on a separate sample so that the guarantee holds in finite samples whatever the working model (Farina et al.
#' 2026). The bound is built from the predicted cumulative incidence \eqn{F_1(t \mid x)}{F1(t | x)} of any model, and the
#' level of that curve is calibrated on calibration data that were not used to fit the model, with censoring (and competing
#' causes) taken into account.
#'
#' \strong{Use it when} a statement about one subject is needed ("at least 1 year with probability 90\%"), rather than a
#' population average.
#' \strong{Use something else when} an interval for the risk itself is needed: \code{predict()} of \code{\link{fg}}, \code{\link{cif_coherent}}.
#' @param fit either a formula \code{Event(time, status) ~ covariates}, with \code{split =} (the function splits \code{data} and fits the
#'   model), or a model of the cumulative incidence of the cause of interest, fitted to the training data:
#'   \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}}, \code{\link{rforest}} (competing risks) or \code{\link{fg_path}}.
#' @param data with a fitted model: calibration data, subjects that were not used to fit \code{fit}, with its covariates and the outcome; with a
#'   formula: all the data, to be split.
#' @param time,status the outcome in \code{data} (names of columns or vectors; \code{0} censored, \code{1, 2, ...} causes). Default: the
#'   response of the formula of \code{fit}.
#' @param cause one cause of interest, a whole number (default: the cause of an \code{fg} fit, else 1).
#' @param alpha miscoverage; the bound holds with probability at least \code{1 - alpha}.
#' @param horizon the horizon \eqn{\tau}{tau}: bounds are searched in \eqn{[0, \tau]}{[0, tau]}; a bound equal to \code{horizon} means
#'   that the model gives no earlier bound with that level. It has no default: it is a choice of the question.
#' @param method \code{"aipcw"} (default; augmented inverse probability of censoring weights), \code{"ipcw"} or \code{"cor"}
#'   (calibrated outcome regression).
#' @param survival all-cause survival model (\code{\link{cox}} of the time to any event) when \code{fit} (or \code{incidence}, if given) holds only the cause of
#'   interest and the data have other causes; not needed for \code{csc}, \code{directcif} and competing-risks forests.
#' @param censoring \code{"km"} (default; Kaplan-Meier of the censoring times of the training data of \code{fit}, or of \code{incidence} if given) or a
#'   \code{\link{cox}} model of the censoring time (status 0 as the event) fitted to the training data.
#' @param split with a formula as \code{fit}: the share of \code{data} used for the calibration, a number between 0 and 1. The data are
#'   cut into folds balanced by status: a share \eqn{1/K} (0.5, 0.25, 0.2) takes one of \eqn{K} folds, any other share the nearest whole
#'   number of 20 folds, so that it is met to the nearest 5\% (0.7 takes 14 of 20). The function then fits the model to the rest and everything it needs (all-cause survival, censoring). Not used with a fitted model.
#' @param model with a formula: \code{"csc"} (default; all causes, so no other model is needed) or \code{"fg"} (cause \code{cause}, with a
#'   \code{\link{cox}} model of the time to any event for the survival function). Refused when a fitted model is given instead of a formula.
#' @param seed,rng seed of the split and generator, as in the other functions with random numbers: \code{rng = "R"} (default) uses
#'   R's generator after \code{set.seed(seed)}, \code{"core"} the generator of the core (needs a whole-number seed).
#' @param incidence \code{NULL} (default: \code{fit}) or a second model of the cumulative incidence, of the classes allowed for \code{fit}, fitted to other subjects of
#'   the population of the calibration data. It is needed when \code{fit} was developed in another population: \code{fit} then only defines the
#'   bounds, and \code{incidence} is the outcome model of \code{"aipcw"} and \code{"cor"}; without it a warning says what the level rests on.
#'   \code{incidence = fit} states that \code{fit} belongs to the population of the calibration data: the result is that of \code{NULL}, without the warning. Not used by \code{"ipcw"}; refused with a formula.
#' @param beta increasing levels in \eqn{[0, 1]}{[0, 1]} searched, starting at 0.
#' @details
#' Bounds are nested, \eqn{L_\beta(x) = \inf\{t \le \tau : F_1(t \mid x) \ge \beta\}}{L_beta(x) = inf{t <= tau : F1(t | x) >= beta}}
#' (\eqn{\tau}{tau} if the set is empty). The level is the largest \eqn{\beta}{beta} for which the mean of the estimating function over
#' the calibration data is not negative, the function being the inverse-probability-of-censoring weighted indicator minus
#' \eqn{1-\alpha}{1 - alpha} (IPCW), its augmented version (AIPCW; Ezzatabadipour and Delino, submitted) or the mean predicted
#' coverage (COR). A mean within 1e-12 of 0 counts as 0, so that rounding does not decide between two levels. The censoring survival function enters through its product-integral hazard. The guarantee is
#' training-conditional and needs independent subjects, censoring independent of the event given the covariates, and calibration data
#' independent of the training data; models with delayed entry, weights, strata or clusters are refused. A model with
#' \code{offset()} is accepted (its variables must be in \code{data}); with a formula and \code{split} no offset is available, because the models of
#' the all-cause survival and of the censoring are fitted with the same right-hand side.
#' The competing-risks form is cited as submitted. The model that supplies the cumulative incidence must not have seen the
#' calibration data; the function warns when both have the same times and event types, and cannot check more.
#'
#' The all-cause survival function \eqn{S} is needed for the augmentation: it is one minus the sum of the incidences when the
#' model holds all causes, one minus the incidence when the data have one event type, and otherwise \code{survival}.
#' Incidences that add up to more than 1 by at most 0.001 are tolerated; more is refused.
#'
#' \strong{A model from another population.} The curve that defines the bounds may be wrong; the calibration does not rely on it. The augmented method
#' is valid when either the censoring model or the outcome model is correct for the calibration data (double robustness). Without \code{incidence} the
#' model \code{fit} is also the outcome model, so that for a model from another population only the censoring model protects the level. Give a model fitted to a
#' training part of the new population as \code{incidence} (a \code{\link{csc}} fit holds all causes, so no \code{survival} is needed) and a censoring model of the same part.
#' The calibration corrects the level, not the order of the subjects: when \code{fit} does not separate the subjects of the new population
#' (\code{\link{assess}}: AUC or C-index near 0.5), the bounds are not longer than one bound common to all subjects.
#' @section Assumptions and how to check them:
#' Subjects are independent and followed from time 0; censoring is independent of the event time given the covariates (check
#' the Cox model of the censoring time given in \code{censoring} with \code{\link{ph_test}}, and compare it with the default
#' Kaplan-Meier); the calibration data are a random sample from the population the bounds will be used for and were not used to
#' fit the model. The guarantee is for a new subject drawn from that population, averaged over it: it is not a statement
#' about every covariate value, and a subject unlike the calibration data has no guarantee. With coarse times (many equal values, such as whole years)
#' the bounds are conservative, those of \code{"cor"} most: its coverage was 1.00 for 80\% bounds in a simulation with times rounded up to 1/4 of the horizon. Use \code{\link{assess}} to see whether
#' the model itself is calibrated; a poor model still gives valid but uninformative (early) bounds.
#' @section Interpreting the result:
#' \code{predict(object, newdata)} gives, for each subject, a time \eqn{L}: the event of interest does not occur before
#' \eqn{L} with probability at least \eqn{1-\alpha}{1 - alpha} (with competing risks the target is the
#' improper subdistribution time, which is infinite when another cause occurs first, so that such a subject never violates the bound). A bound of 0 says that
#' no later time is supported at that level; a bound equal to \code{horizon} says that the event is not expected before the horizon.
#' In the plot, each curve is the mean of an estimating function over the levels \eqn{\beta}{beta}; the calibrated level is
#' the last one at which the curve is still not below 0 (dashed vertical line). Curves that agree show that the choice of method
#' does not matter; curves that disagree show that the censoring or survival model matters.
#' @section Messages and common problems:
#' \describe{
#'   \item{"give the horizon"}{the horizon is a choice of the question and has no default.}
#'   \item{"... give the all-cause survival function as survival ="}{a model of one cause (\code{fg}) and data with other causes.}
#'   \item{"... add up to more than 1"}{the model gives impossible incidences for some subjects; give \code{survival =}.}
#'   \item{"data holds the subjects that the model was fitted to"}{a warning: the bounds have no guarantee; calibrate on other subjects.}
#'   \item{"the model given as fit is also the outcome model ..."}{a warning of \code{"aipcw"} and \code{"cor"} without \code{incidence}. The function cannot
#'     see where \code{fit} was developed. In another population: give a local model as \code{incidence}; in the same population: \code{incidence = fit}.}
#'   \item{"the model has delayed entry, case weights, ..."}{the theory is for independent subjects followed from time 0.}
#'   \item{"the model given as incidence ..."}{the second model does not hold the cause of interest, gives missing predictions for \code{data}, or (a warning) was fitted to the
#'     calibration data.}
#'   \item{"the censoring survival function reaches 0 before the horizon"}{no subject is followed to the horizon; lower it.}
#' }
#' @section Works with:
#' \code{\link{csc}}, \code{\link{fg}} (with \code{survival =} when other causes occur), \code{\link{fg_path}}, \code{\link{directcif}} (all causes),
#' competing-risks \code{\link{rforest}}; \code{censoring} takes \code{\link{cox}}. The result answers \code{print}, \code{summary},
#' \code{as.data.frame}, \code{predict}, \code{plot}, \code{autoplot}, \code{nobs}, \code{formula} and \code{\link{sx_references}}; \code{coef},
#' \code{vcov}, \code{confint}, \code{logLik}, \code{residuals}, \code{update} and \code{model.matrix} stop with a message, and the
#' evaluators (\code{\link{assess}}, \code{\link{compare_models}}) do not take it: give them the model.
#' @section Validation:
#' No published code is available as an oracle; the check is a simulation with a known truth (constant cause-specific hazards,
#' the true improper time of 20000 new subjects generated). Small study, 10 replications of each setting (1000 training
#' subjects, 300 or 1000 calibration subjects, a correct and a misspecified \code{csc} model, the three methods): mean coverage of
#' the 90\% bounds 0.898 to 0.907 (lowest single replication 0.876), of the 80\% bounds 0.792 to 0.810 (lowest 0.767). The
#' guarantee is conditional on the training data and holds up to the sampling error of the calibration set, so single
#' replications can fall a little below the level. A longer study is left to the final validation.
#'
#' A model from another population with a censoring model that ignores a covariate (12 replications, 1200 training and 1200 calibration subjects, 80\% bounds): mean
#' coverage 0.81 with a local outcome model as \code{incidence}, 0.68 without it, 0.73 for \code{"ipcw"}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return an object of class \code{SurvXPredictiveBound}: \code{predict(object, newdata)} gives the bounds, \code{summary()} the
#'   calibrated levels, \code{plot()} the estimating functions. Slots: \code{beta_hat} (calibrated level), \code{beta_all} (levels of the
#'   three methods), \code{beta}, \code{mean_ipcw}, \code{mean_aipcw}, \code{coverage_cor} (the calibration curves), \code{bound} (the bound of
#'   each calibration subject), \code{horizon}, \code{alpha}, \code{n}.
#' @references
#' Farina R, Tchetgen Tchetgen E, Kuchibhotla AK (2026). Doubly robust and efficient calibration of prediction sets for
#'   right-censored time-to-event outcomes. Biometrika 113(3):asag036.
#'
#' Ezzatabadipour H, Delino R (submitted). Doubly robust calibration of lower predictive bounds for a cause-specific event time
#'   under competing risks. Submitted to Biometrics.
#'
#' All references: \code{sx_references("predictive_bound")}.
#' @seealso \code{\link{csc}}, \code{\link{fg}}, \code{\link{cif_coherent}}, \code{\link{assess}}
#' @examples
#' set.seed(1)
#' gen <- function(n) {
#'   x <- rnorm(n); h1 <- 0.4 * exp(0.5 * x)
#'   t <- rexp(n, h1 + 0.3); cause <- ifelse(runif(n) < h1 / (h1 + 0.3), 1L, 2L); cens <- rexp(n, 0.15)
#'   data.frame(x = x, time = pmin(t, cens), status = ifelse(t <= cens, cause, 0L))
#' }
#' train <- gen(800); calib <- gen(800)
#' fit <- csc(Event(time, status) ~ x, data = train)
#' # incidence = fit: the model is from the population of calib
#' pb <- predictive_bound(fit, calib, alpha = 0.1, horizon = 6, incidence = fit)
#' pb
#' ## the same from one data set: the function splits it
#' predictive_bound(Event(time, status) ~ x, rbind(train, calib), split = 0.5, seed = 1, horizon = 6)
#' predict(pb, data.frame(x = c(-1, 0, 1)))
#' ## a model from another population: local models of the outcome and of the censoring
#' other <- gen(800); other$time <- 2 * other$time
#' old <- csc(Event(time, status) ~ x, data = other)
#' cens <- cox(Event(time, status == 0) ~ x, data = train)
#' predictive_bound(old, calib, alpha = 0.1, horizon = 6, incidence = fit, censoring = cens)
#' plot(pb)
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
predictive_bound <- function(fit, data, time = NULL, status = NULL, cause = NULL, alpha = 0.1, horizon,
                             method = c("aipcw", "ipcw", "cor"), survival = NULL, censoring = "km",
                             beta = seq(0, 1, length.out = 201L), split = NULL, model = c("csc", "fg"), seed = NULL,
                             rng = c("R", "core"), incidence = NULL) {
  .sx_check_args()
  if (!is.null(cause) && length(cause) != 1L) stop("cause must be one whole number, 1 or larger", call. = FALSE)
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  method <- match.arg(method)
  if (!missing(model) && !inherits(fit, "formula")) stop("model = is used with a formula: a fitted model was given", call. = FALSE)
  model <- match.arg(model)
  if (missing(horizon)) horizon <- NULL
  if (inherits(fit, "formula")) {
    if (is.null(split)) stop("a formula needs split = , the share of the data kept for the calibration (for example 0.5); or fit the model to the training data and give it", call. = FALSE)
    if (!is.null(survival)) stop("survival = is used with a fitted model; with a formula the all-cause model is fitted by the function", call. = FALSE)
    if (!is.null(incidence)) stop("incidence = is used with a fitted model from another population; with a formula the model is fitted to the training part of data and is its own outcome model", call. = FALSE)
    seed <- .sx_seed_used <- .resolve_seed(seed, match.arg(rng))
    pr <- .pb_split(fit, data, split, model, if (is.null(cause)) 1L else as.integer(cause), censoring, seed, match.arg(rng))
    out <- .pb_run(pr$fit, pr$calib, time, status, cause, alpha, horizon, method, pr$survival, pr$censoring, beta, cl)
    out@split_n <- c(pr$n_train, pr$n_calib)
    return(out)
  }
  if (!is.null(split)) stop("split = is used with a formula; a fitted model was already fitted to the training data: give the calibration data as data", call. = FALSE)
  out <- .pb_run(fit, data, time, status, cause, alpha, horizon, method, survival, censoring, beta, cl, incidence)
  if (is.null(incidence) && method != "ipcw")
    warning("the model given as fit is also the outcome model of method = \"", method, "\". If it was developed in another population, the level rests on ",
            if (method == "aipcw") "the censoring model alone" else "a model that may be wrong there",
            ": give a model fitted to other subjects of the population of data as incidence. If it was fitted in that population, incidence = fit states it (same result, no warning)", call. = FALSE)
  out
}

# splitting of the data (folds of the core, balanced by status) and the models fitted to the training part
.pb_split <- function(formula, data, split, model, cause, censoring, seed, rng) {
  if (!is.data.frame(data)) stop("give the data as a data frame (data = )", call. = FALSE)
  if (!is.numeric(split) || length(split) != 1L || !isTRUE(split > 0 && split < 1)) stop("split must be a number between 0 and 1 (the share used for the calibration)", call. = FALSE)
  lhs <- formula[[2L]]
  if (!is.call(lhs) || !identical(as.character(lhs[[1L]]), "Event") || length(lhs) != 3L)
    stop("the left-hand side of the formula must be Event(time, status)", call. = FALSE)
  cd <- .sx_compare_data(formula, data)          # the dot written out: the models of any event and of the censoring must not see the outcome as a covariate
  formula <- cd$formula; d <- cd$data
  f <- .sx_frame(formula, d)
  if (length(f$status) != nrow(d)) stop("a term of the formula has no value in ", nrow(d) - length(f$status), " row(s) where data has no missing value, for example the logarithm of a negative number: remove these rows or make the variable a column of data", call. = FALSE)
  # one fold of K when the share is 1/K (K a whole number); otherwise 20 folds, so that the share is met to the nearest 5%
  K <- as.integer(.sx_ew("round", .sx_ew("div", 1, split))); take <- 1L
  if (K < 2L || .sx_cmp("gt", .sx_ew("abs", .sx_ew("sub", .sx_ew("mul", K, split), 1)), 1e-8)) {
    K <- 20L
    take <- min(max(as.integer(.sx_ew("round", .sx_ew("mul", 20, split))), 1L), 19L)
  }
  seed <- .resolve_seed(seed, rng)
  fold <- .sx_folds(as.integer(f$status), K, seed)
  cal <- fold <= take
  tr <- d[!cal, , drop = FALSE]; ca <- d[cal, , drop = FALSE]
  rhs <- formula[[3L]]; st <- as.double(f$status)[!cal]
  # a Cox model of the training data whose event is any event or the censoring; the column of the event is added to a copy of the data
  other <- function(var, event) {
    tr[[var]] <- as.integer(event)
    cox(stats::as.formula(call("~", call("Event", lhs[[2L]], as.name(var)), rhs), env = environment(formula)), data = tr)
  }
  fit <- if (model == "csc") csc(formula, data = tr) else fg(formula, data = tr, cause = cause)
  survival <- if (model == "fg") other(".pb_any", .sx_cmp("gt", st, 0)) else NULL
  cens <- if (identical(censoring, "cox")) other(".pb_cens", .sx_cmp("eq", st, 0)) else censoring
  list(fit = fit, calib = ca, survival = survival, censoring = cens, n_train = nrow(tr), n_calib = nrow(ca))
}

.pb_run <- function(fit, data, time, status, cause, alpha, horizon, method, survival, censoring, beta, cl, incidence = NULL) {
  if (is.null(horizon) || !is.numeric(horizon) || length(horizon) != 1L || !isTRUE(horizon > 0) || !is.finite(horizon))
    stop("give the horizon, one positive number: the bounds are searched in [0, horizon] (horizon = )", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !isTRUE(alpha > 0 && alpha < 1)) stop("alpha must be a number between 0 and 1", call. = FALSE)
  if (!is.numeric(beta) || length(beta) < 2L || anyNA(beta) || any(beta < 0 | beta > 1) || is.unsorted(beta, strictly = TRUE) || beta[1L] != 0)
    stop("beta must be increasing levels in [0, 1] that start at 0", call. = FALSE)
  if (!S7::S7_inherits(fit))
    stop("fit must be a model of the cumulative incidence fitted by fg(), csc(), directcif(), rforest() or fg_path(); an object of class '",
         class(fit)[1L], "' is not one", call. = FALSE)
  .pb_refuse(fit)
  if (missing(data) || !is.data.frame(data)) stop("give the calibration data as a data frame (data = )", call. = FALSE)
  st_fit <- if (S7::prop_exists(fit, "status")) fit@status else NULL
  if (is.null(cause)) cause <- if (S7::S7_inherits(fit, FineGrayFit) || S7::S7_inherits(fit, SurvXFGPath)) fit@cause else 1L
  cause <- as.integer(cause)
  parts <- .pb_parts(fit)                        # before the outcome is read by the formula of the model
  o <- .assess_outcome(if (S7::S7_inherits(incidence)) list(fit, incidence) else list(fit), time, status, data)
  d <- o$data; tm <- o$time; st <- o$status
  if (length(st_fit) == length(tm) && identical(as.double(fit@time), as.double(tm)) && identical(as.integer(st_fit), as.integer(st)))
    warning("data holds the subjects that the model was fitted to: the bounds are calibrated on the training data and their level is not guaranteed. Give data that were not used for the fit, or a formula with split = ", call. = FALSE)
  g_in <- .sx_cmp("lt", tm, horizon)
  grid <- sort(unique(c(0, tm[g_in], horizon)))
  cur <- .pb_curves(parts, cause, d, grid)
  competing <- any(!st %in% c(0L, cause))
  loc <- if (is.null(incidence)) NULL else .pb_incidence(incidence, cause, d, grid, tm, st)       # the outcome model, when it is not fit
  sv <- .pb_survival(if (is.null(loc)) cur else loc, survival, d, grid, competing)
  cs <- .pb_censoring(censoring, if (is.null(loc)) fit else incidence, d, grid)
  s3 <- ifelse(st == 0L, 0L, ifelse(st == cause, 1L, 2L))
  n <- length(tm); g <- length(grid); nb <- length(beta)
  r <- .C(SX_lpb_calibrate, as.integer(n), as.integer(g), as.double(grid), as.double(tm), as.integer(s3), .rm(cur$F1), as.integer(!is.null(loc)),
          if (is.null(loc)) double(1) else .rm(loc$F1), .rm(sv$S),
          .rm(cs$G), as.integer(nb), as.double(beta), as.double(alpha), 1L, w = double(nb), u = double(nb), cov = double(nb),
          best = integer(3L), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L)
    stop("a predicted cumulative incidence, survival or censoring probability left (0, 1]: the censoring survival function reaches 0 before the horizon, or the model gives incidences that add up to more than 1. Lower the horizon or use cif_coherent() curves", call. = FALSE)
  .sx_rc(r$rc, "calibration of the predictive bound")
  bi <- r$best + 1L
  names(bi) <- c("ipcw", "aipcw", "cor")
  if (any(bi < 1L)) stop("no level of beta satisfies the calibration condition: the model or the calibration data give no valid bound", call. = FALSE)
  bh <- stats::setNames(beta[bi], names(bi))
  bnd <- .C(SX_lpb_bounds, as.integer(n), as.integer(g), as.double(grid), .rm(cur$F1), 1L, as.double(bh[method]), out = double(n),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(bnd$rc, "predictive bounds")
  SurvXPredictiveBound(model_call = cl, settings = .sx_settings(), fit = fit, part = cur$main, grid = grid, beta = as.double(beta), mean_ipcw = r$w, mean_aipcw = r$u,
    coverage_cor = r$cov, method = method, beta_hat = as.double(bh[method]), beta_all = as.double(bh), alpha = as.double(alpha),
    horizon = as.double(horizon), cause = cause, n = as.integer(n), n_event = as.integer(sum(s3 == 1L)), n_censored = as.integer(sum(s3 == 0L)),
    survival_source = sv$source, censoring_source = cs$source, incidence_source = if (is.null(loc)) NULL else loc$main$label, bound = bnd$out, split_n = NULL)
}

S7::method(predict, SurvXPredictiveBound) <- function(object, newdata, level = NULL, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "predictive_bound()", object@cause)
  if (missing(newdata) || !is.data.frame(newdata)) stop("give newdata, a data frame with the covariates of the model", call. = FALSE)
  F1 <- .coherent_curve(object@part, newdata, object@grid)
  if (anyNA(F1)) stop("the model gave missing predictions for newdata", call. = FALSE)
  r <- .C(SX_lpb_bounds, as.integer(nrow(newdata)), as.integer(length(object@grid)), as.double(object@grid), .rm(F1), 1L,
          as.double(object@beta_hat), out = double(nrow(newdata)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "predictive bounds")
  r$out
}

S7::method(print, SurvXPredictiveBound) <- function(x, ...) {
  cat("Lower predictive bound, level ", format(100 * (1 - x@alpha)), "%, cause ", x@cause, ", horizon ", format(x@horizon), "\n", sep = "")
  cat("Method: ", x@method, "; calibrated level beta = ", format(x@beta_hat), "\n", sep = "")
  cat("Calibration: ", x@n, " subjects, ", x@n_event, " events of the cause, ", x@n_censored, " censored\n", sep = "")
  cat("Model: ", x@part$label, if (!is.null(x@incidence_source)) paste0("\nOutcome model: ", x@incidence_source), "\nSurvival: ", x@survival_source, "\nCensoring: ", x@censoring_source, "\n", sep = "")
  invisible(x)
}

S7::method(summary, SurvXPredictiveBound) <- function(object, ...)
  data.frame(method = c("ipcw", "aipcw", "cor"), beta = object@beta_all, chosen = c("ipcw", "aipcw", "cor") == object@method)

S7::method(as.data.frame, SurvXPredictiveBound) <- function(x, row.names = NULL, optional = FALSE, ...) {
  .sx_method_cause(list(...), x, "as.data.frame()")
  data.frame(beta = x@beta, mean_ipcw = x@mean_ipcw, mean_aipcw = x@mean_aipcw, coverage_cor = x@coverage_cor)
}

.pb_no <- function(what, why) { force(what); force(why); function(object, ...) stop(what, "() is not defined for a predictive bound: ", why, call. = FALSE) }
S7::method(coef, SurvXPredictiveBound) <- .pb_no("coef", "use coef() of the model it is built on")
S7::method(vcov, SurvXPredictiveBound) <- .pb_no("vcov", "use vcov() of the model it is built on")
S7::method(confint, SurvXPredictiveBound) <- .pb_no("confint", "the bound is a one-sided prediction bound, not a confidence interval")
S7::method(logLik, SurvXPredictiveBound) <- .pb_no("logLik", "there is no likelihood")
S7::method(residuals, SurvXPredictiveBound) <- .pb_no("residuals", "use residuals() of the model it is built on")
S7::method(nobs, SurvXPredictiveBound) <- function(object, ...) object@n
S7::method(formula, SurvXPredictiveBound) <- function(x, ...) stats::formula(x@fit)
S7::method(update, SurvXPredictiveBound) <- .pb_no("update", "call predictive_bound() again")
local({
  g <- S7::new_external_generic("stats", "model.matrix", "object")
  S7::method(g, SurvXPredictiveBound) <- .pb_no("model.matrix", "use model.matrix() of the model it is built on")
})

.pb_plot_data <- function(x, title, subtitle, xlab, ylab, caption, chosen) {
  lb <- list(title = "Calibration of the lower predictive bound",
             sub = paste0(format(100 * (1 - x@alpha)), "% bound, cause ", x@cause, ", horizon ", format(x@horizon)),
             xlab = "Level beta of the nested bounds", ylab = "Mean estimating function (calibrated where it leaves 0)")
  lb <- .sx_override(lb, title, subtitle, xlab, ylab)
  cap <- if (inherits(caption, "sx_auto"))
    paste0("Chosen method: ", x@method, " (beta = ", format(x@beta_hat), if (chosen) ", vertical line", "); IPCW and AIPCW: mean of the estimating function; COR: mean coverage minus ",
           format(1 - x@alpha), "; n = ", x@n) else caption
  list(lb = lb, caption = cap, cor = .sx_ew("sub", x@coverage_cor, 1 - x@alpha))
}

S7::method(plot, SurvXPredictiveBound) <- function(x, reference = TRUE, chosen = TRUE, legend = TRUE, title = .sx_auto, subtitle = .sx_auto,
                                                   xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, col = NULL, lty = c(1, 2, 3), lwd = 2, ...) {
  .sx_check_args()
  .sx_method_cause(list(...), x, "plot()")
  p <- .pb_plot_data(x, title, subtitle, xlab, ylab, caption, chosen)
  col <- rep_len(col %||% .okabe_ito, 3L); lty <- rep_len(lty, 3L)
  yr <- range(c(0, x@mean_ipcw, x@mean_aipcw, p$cor))
  leg_plan <- if (legend) .sx_legend_plan(c("IPCW", "AIPCW", "COR"), 0.85) else list(lines = 0)   # the legend sits below the panel
  op <- graphics::par(mar = c((if (is.null(p$caption)) 5 else 6.2) + leg_plan$lines, 4.6, 3.6, 1)); on.exit(graphics::par(op))
  .sx_canvas(list(...), range(x@beta), yr, type = "n", xlab = "", ylab = "", las = 1)
  .sx_mtext(p$lb$xlab, side = 1, line = 2.3); .sx_mtext(p$lb$ylab, side = 2, line = 3.2)
  .sx_title(p$lb$title, line = 1.9); .sx_mtext(p$lb$sub, side = 3, line = 0.5, cex = 0.85)
  .sx_mtext(p$caption, side = 1, line = 4.6, cex = 0.72)
  if (reference) graphics::abline(h = 0, col = "grey60", lty = 3)
  graphics::lines(x@beta, x@mean_ipcw, col = col[1L], lty = lty[1L], lwd = lwd)
  graphics::lines(x@beta, x@mean_aipcw, col = col[2L], lty = lty[2L], lwd = lwd)
  graphics::lines(x@beta, p$cor, col = col[3L], lty = lty[3L], lwd = lwd)
  if (chosen) graphics::abline(v = x@beta_hat, col = "grey30", lty = 4)
  if (legend) .sx_legend_below(c("IPCW", "AIPCW", "COR"), cex = 0.85, lwd = lwd, col = col, lty = lty)
  invisible(x)
}

S7::method(autoplot, SurvXPredictiveBound) <- function(object, reference = TRUE, chosen = TRUE, legend = TRUE, title = .sx_auto,
                                                       subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, col = NULL,
                                                       lty = c(1, 2, 3), lwd = 0.9, ...) {
  .sx_check_args()
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  p <- .pb_plot_data(object, title, subtitle, xlab, ylab, caption, chosen)
  col <- rep_len(col %||% .okabe_ito, 3L); lty <- rep_len(lty, 3L)
  nm <- c("IPCW", "AIPCW", "COR"); nb <- length(object@beta)
  d <- data.frame(beta = rep(object@beta, 3L), value = c(object@mean_ipcw, object@mean_aipcw, p$cor),
                  series = factor(rep(nm, each = nb), levels = nm))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$beta, y = .data$value, colour = .data$series, linetype = .data$series))
  if (reference) g <- g + ggplot2::geom_hline(yintercept = 0, colour = "grey60", linetype = 3)
  if (chosen) g <- g + ggplot2::geom_vline(xintercept = object@beta_hat, colour = "grey30", linetype = 4)
  g + ggplot2::geom_line(linewidth = lwd) + ggplot2::scale_colour_manual(values = stats::setNames(col, nm), name = NULL) +
    ggplot2::scale_linetype_manual(values = stats::setNames(lty, nm), name = NULL) +
    ggplot2::labs(x = p$lb$xlab, y = p$lb$ylab, title = p$lb$title, subtitle = p$lb$sub, caption = p$caption) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = if (legend) "top" else "none")
}
