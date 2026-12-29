# Coherent cumulative incidences (ADR-036): layout and calls of the core (sc_fg_baseline_influence, sc_cif_grid,
# sc_cif_project, sc_cif_coherent); no numerical computation in R.

# the data arguments of the core for an fg() fit, from the settings stored in the fit
.fg_core_args <- function(fit) {
  n <- length(fit@time); p <- ncol(fit@X)
  cl <- if (is.null(fit@cluster)) NULL else match(fit@cluster, unique(fit@cluster)) - 1L
  nc <- if (is.null(cl)) n else length(unique(cl))
  ew <- fit@entry_weights %||% "zhang"
  opt <- function(x, mode) if (is.null(x)) vector(mode, 1L) else { storage.mode(x) <- mode; x }
  pc <- if (is.null(fit@cens_z)) 0L else ncol(fit@cens_z); pt <- if (is.null(fit@trunc_z)) 0L else ncol(fit@trunc_z)
  list(n_cl = nc, args = list(as.integer(n), as.integer(p), as.integer(!is.null(fit@entry)),
    opt(fit@entry, "double"), as.double(fit@time), as.integer(fit@status), as.integer(fit@cause), .rm(fit@X),
    as.integer(!is.null(fit@weights)), opt(fit@weights, "double"), as.integer(!is.null(fit@offset)), opt(fit@offset, "double"),
    as.integer(!is.null(fit@strata)), opt(fit@strata, "integer"), as.integer(!is.null(fit@cens_group)), opt(fit@cens_group, "integer"),
    as.integer(pc > 0L), as.integer(pc), if (pc) .rm(fit@cens_z) else double(1), as.integer(pt), if (pt) .rm(fit@trunc_z) else double(1),
    as.integer(ew == "geskus"), as.integer(!is.null(cl)), opt(cl, "integer"), as.integer(if (is.null(cl)) 0L else nc),
    100L, 1e-10))
}

# the influence of the case weights of an fg() fit on its baseline and coefficients
.fg_influence <- function(fit, threads = 1L) {
  a <- .fg_core_args(fit); nc <- a$n_cl; p <- ncol(fit@X)
  call <- function(query, m) do.call(.C, c(list(SX_fg_baseline_influence), a$args, list(as.integer(query), m = as.integer(m), beta = double(p), zref = double(p), time = double(max(m, 1L)),
    stratum = integer(max(m, 1L)), cumhaz = double(max(m, 1L)), infl_beta = double(if (query) 1L else nc * p),
    infl_cumhaz = double(if (query) 1L else nc * m), rc = integer(1), threads = as.integer(threads), NAOK = TRUE, PACKAGE = "SurvX")))
  r <- call(1L, 0L); .sx_rc(r$rc, "influence of the Fine-Gray baseline")
  r <- call(0L, r$m); .sx_rc(r$rc, "influence of the Fine-Gray baseline")
  list(n_cl = nc, m = r$m, p = p, time = r$time, stratum = r$stratum, cumhaz = r$cumhaz, infl_cumhaz = r$infl_cumhaz,
       infl_beta = r$infl_beta, beta = r$beta, zref = r$zref)
}

# estimates, standard errors and intervals of K fg() fits for the rows of newdata (sc_cif_coherent)
.coherent_fg_call <- function(fits, newdata, times, tau, B, seed, gamma, level, threads = 1L) {
  K <- length(fits); nt <- length(times)
  inf <- lapply(fits, .fg_influence, threads = threads)
  X <- lapply(fits, function(f) .sx_newX(f, newdata))
  nn <- nrow(X[[1L]])
  if (any(vapply(X, anyNA, logical(1)))) stop("newdata has missing values in the covariates of a model", call. = FALSE)
  off <- lapply(fits, function(f) .sx_newoffset(f, newdata))
  str <- lapply(fits, function(f) .sx_newstrata(f, newdata))
  has_off <- !all(vapply(off, is.null, logical(1))); has_s <- !all(vapply(str, is.null, logical(1)))
  offm <- if (has_off) t(vapply(off, function(o) if (is.null(o)) double(nn) else as.double(o), double(nn))) else double(1)
  if (has_off && nn == 1L) offm <- matrix(offm, 1L)
  strm <- if (has_s) t(vapply(str, function(o) if (is.null(o)) integer(nn) else as.integer(o), integer(nn))) else integer(1)
  if (has_s && nn == 1L) strm <- matrix(strm, 1L)
  cat_of <- function(x) unlist(lapply(inf, `[[`, x), use.names = FALSE)
  size <- nn * K * nt
  use_r <- B > 0L && !.seed_core(seed)
  run <- function() .C(SX_cif_coherent, as.integer(K), as.integer(inf[[1L]]$n_cl), as.integer(cat_of("m")), as.integer(cat_of("p")),
    as.double(cat_of("time")), as.integer(cat_of("stratum")), as.double(cat_of("cumhaz")), as.double(cat_of("infl_cumhaz")),
    as.double(cat_of("infl_beta")), as.double(cat_of("beta")), as.double(cat_of("zref")), as.integer(nn),
    as.double(unlist(lapply(X, .rm), use.names = FALSE)), as.integer(has_off), as.double(offm), as.integer(has_s), as.integer(strm),
    as.integer(nt), as.double(times), as.double(tau), as.integer(B), as.double(gamma), as.double(level), F = double(size),
    se = double(size), G = double(size), lower = double(size), upper = double(size), levels = double(nn * K), removed = double(nn),
    kappa = double(nn), rc = integer(1), use_r = as.integer(use_r), seed = as.double(seed), threads = as.integer(threads), NAOK = TRUE, PACKAGE = "SurvX")
  r <- if (use_r) .with_seed(seed, run()) else run()
  .sx_rc(r$rc, "coherent cumulative incidences")
  c(r[c("F", "se", "G", "lower", "upper", "levels", "removed", "kappa")], list(n = nn))
}

.check_threads <- function(threads) {
  if (!is.numeric(threads) || length(threads) != 1L || !isTRUE(threads >= 1 && threads == round(threads)))
    stop("threads must be a whole number of at least 1", call. = FALSE)
}

# standard errors and complementary log-log limits of the predicted incidence of one fg() fit (predict(se = TRUE))
.fg_predict_se <- function(object, newdata, times, cif, level, threads = 1L) {
  .check_threads(threads)
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level > 0 && level < 1)) stop("level must be a number between 0 and 1", call. = FALSE)
  nd <- if (is.null(newdata)) stop("se = TRUE needs newdata", call. = FALSE) else newdata
  X <- .sx_newX(object, nd); nr <- nrow(cif); nt <- ncol(cif)
  if (anyNA(X)) stop("newdata has missing values in the covariates of a model", call. = FALSE)
  off <- .sx_newoffset(object, nd); s <- .sx_newstrata(object, nd)
  r <- do.call(.C, c(list(SX_fg_cif_se), .fg_core_args(object)$args, list(as.integer(nr), .rm(X), as.integer(!is.null(off)),
    as.double(off %||% 0), as.integer(!is.null(s)), as.integer(s %||% 0L), as.integer(nt), as.double(times), F = double(nr * nt),
    se = double(nr * nt), rc = integer(1), threads = as.integer(threads), NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "standard errors of the incidences")
  se <- .matrix_rm(r$se, nr, nt, dimnames(cif))
  lim <- .cif_limits(cif, se, level)
  list(cif = cif, se = se, lower = matrix(lim$lower, nr, nt, dimnames = dimnames(cif)),
       upper = matrix(lim$upper, nr, nt, dimnames = dimnames(cif)))
}

# complementary log-log limits of cumulative incidences given as matrices or vectors (sc_cif_interval); the order of the
# values is kept
.cif_limits <- function(Fv, se, level) {
  n <- length(Fv)
  r <- .C(SX_cif_interval, as.integer(n), as.double(Fv), as.double(se), as.double(.sx_qnorm(.sx_upper_prob(level))),
          lower = double(n), upper = double(n), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "intervals")
  r[c("lower", "upper")]
}

SurvXCoherentCIF <- S7::new_class("SurvXCoherentCIF", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    estimates = S7::class_data.frame,  # subject, cause, time, the separate and the coherent incidences
    levels = S7::class_any,            # n x K: the levels c_k of min(F_k, c_k)
    removed = S7::class_numeric,       # common removed area of each subject (0: nothing changed)
    kappa = S7::class_any,             # tolerance of the interval rule per subject, or NULL
    causes = S7::class_integer,
    models = S7::class_character,
    times = S7::class_numeric,
    tau = S7::class_numeric,
    level = S7::class_numeric,
    interval = S7::class_logical,
    B = S7::class_integer,
    gamma = S7::class_numeric,
    n = S7::class_integer))

# the causes one argument of cif_coherent() provides: list(fit, cause, label)
.coherent_parts <- function(fit, name) {
  .sx_no_supermodel(fit, "cif_coherent()")
  num <- if (nzchar(name)) suppressWarnings(as.integer(name)) else NA_integer_
  if (nzchar(name) && !is.na(num) && as.character(num) != name) num <- NA_integer_
  one <- function(k, label) list(fit = fit, cause = as.integer(k), label = label)
  own <- function(k, label) {
    if (!is.na(num) && num != k) stop("the model named '", name, "' was fitted for cause ", k, ", not for cause ", num, call. = FALSE)
    list(one(k, label))
  }
  many <- function(ks, label) {
    if (!is.na(num)) { if (!num %in% ks) stop(label, ": there is no cause ", num, call. = FALSE); ks <- num }
    lapply(ks, one, label = label)
  }
  if (S7::S7_inherits(fit, FineGrayFit)) return(own(fit@cause, "Fine-Gray"))
  if (S7::S7_inherits(fit, FrailtyFit)) {
    if (is.null(fit@fg_cause)) stop("cif_coherent() takes cumulative incidences; this frailty model is a model of the survival function. Fit fg() with frailty()", call. = FALSE)
    return(own(fit@fg_cause, "Fine-Gray with frailty"))
  }
  if (S7::S7_inherits(fit, DirectCIFFit))
    return(many(if (fit@estimation == "weighted") fit@interest else seq_len(fit@K), "directcif"))
  if (S7::S7_inherits(fit, CSCFit) && !S7::S7_inherits(fit, LandmarkSuperCSCFit)) return(many(seq_len(fit@K), "cause-specific Cox"))
  if (S7::S7_inherits(fit, ParCSCFit)) return(many(seq_len(fit@K), "parametric cause-specific"))
  if (S7::S7_inherits(fit, SurvXForest)) {
    if (fit@family != "competing") stop("cif_coherent() takes a random forest only when it was fitted to competing risks", call. = FALSE)
    return(many(seq_len(fit@ncause), "random forest"))
  }
  if (S7::S7_inherits(fit, SurvXFGPath)) return(own(fit@cause, "penalised Fine-Gray"))
  if (S7::S7_inherits(fit, BinRegFit) || S7::S7_inherits(fit, BinRegJointFit) || S7::S7_inherits(fit, PseudoGLMFit))
    stop("cif_coherent() needs predicted curves; cifreg_binom() and pseudo_glm() model the risk at chosen times only. Use fg() or directcif()", call. = FALSE)
  stop("cif_coherent() takes models of cumulative incidences (fg(), directcif(), csc(), rforest()); an object of class '",
       sub("^SurvX::", "", class(fit)[1L]), "' is not one", call. = FALSE)
}

# predicted curves of one cause at the grid (rows of newdata x times)
.coherent_curve <- function(part, newdata, grid) {
  f <- part$fit
  out <- if (S7::S7_inherits(f, FineGrayFit) || S7::S7_inherits(f, SurvXFGPath)) stats::predict(f, newdata, grid)
         else if (S7::S7_inherits(f, FrailtyFit)) stats::predict(f, newdata, grid, type = "cif")
         else if (S7::S7_inherits(f, SurvXForest)) stats::predict(f, newdata, type = "cif", times = grid, cause = part$cause)
         else stats::predict(f, newdata, grid, cause = part$cause)
  matrix(as.double(out), nrow(newdata), length(grid))
}

#' Coherent cumulative incidences from separately fitted models
#'
#' @description
#' Cumulative incidences predicted by models fitted one cause at a time, such as one \code{\link{fg}}
#' model per cause, can add up to more than one, which is impossible. \code{cif_coherent()} replaces the
#' predicted curves of every subject by the nearest curves that are non-decreasing and add up to at most
#' one up to the horizon \code{tau}. The fitted models and their coefficients are not changed.
#'
#' \strong{Use it when} separate models of the cumulative incidence are reported together as risks of one
#' subject (Austin et al. 2022).
#' \strong{Use something else when} only coherent risks are needed and the subdistribution hazard ratios are
#' not: \code{\link{csc}} and \code{\link{rforest}} are coherent by construction.
#' @param ... two or more fitted models of different causes: \code{\link{fg}} fits (also with
#'   \code{frailty()}), \code{\link{fg_path}} (at its selected penalty), \code{\link{directcif}}, \code{\link{csc}} and competing-risks
#'   \code{\link{rforest}} fits. An argument named by a number, such as \code{"2" = fit}, takes that cause
#'   of a model that holds several causes; without a name all its causes are used. A subset of the causes
#'   is allowed.
#' @param newdata data frame of the subjects, with the variables of every model.
#' @param times times at which the incidences are returned (not negative).
#' @param tau horizon up to which the curves are made coherent; at least \code{max(times)} (default).
#' @param interval confidence intervals: \code{TRUE} is possible only when every model is an \code{fg()}
#'   fit without \code{frailty()}, all fitted to the same rows (same times, event codes, entry times,
#'   case weights and clusters). The default (\code{NULL}) computes them in that case.
#' @param level confidence level.
#' @param B number of multiplier draws of the intervals.
#' @param gamma constant of the rule that decides which constraints are treated as active in the
#'   intervals (Fang and Santos 2019): a number between 0 and 1.
#' @param seed seed of the multiplier draws: a whole number, or \code{NULL} (default) to take the seed
#'   from R's generator.
#' @param rng \code{"R"} (default) draws with R's generator; \code{"core"} uses the generator of the core
#'   with the given seed and leaves R's generator untouched.
#' @param threads number of threads (at most 1024) of the computations of the intervals; the results do not depend on it.
#'   With many subjects (thousands) several threads shorten the run.
#' @details
#' For every subject the coherent curves are \eqn{G_k(t) = \min\{F_k(t), c_k\}}{G_k(t) = min(F_k(t), c_k)}
#' with levels \eqn{c_k} that add up to one; every curve with a level above zero loses the same area
#' \eqn{\int (F_k - c_k)_+ dt}{integral of (F_k - c_k)+}. When the predicted incidences at \code{tau} add up
#' to at most one, nothing is changed. \eqn{G} is the projection of \eqn{F} on a closed convex set
#' (Zarantonello 1971), so that for any coherent true incidences \eqn{F_0} the summed integrated squared
#' error of \eqn{G} is not larger than that of \eqn{F}. This holds for every subject. It does not say that
#' one cause at one time is improved.
#'
#' \strong{Intervals.} The separate incidences have complementary log-log limits from the infinitesimal
#' jackknife of the coefficients and of the baseline hazard (Zhang, Zhang and Fine 2011), the estimation of
#' the censoring and entry distributions included. The coherent incidences have symmetric limits, the
#' estimate plus and minus the quantile of the absolute value of its directional derivative applied to
#' multiplier draws of the same influence functions (Fang and Santos 2019; Hong and Li 2018; Lin, Wei and
#' Ying 1993). The intervals do not include model misspecification: where a model is wrong they refer to
#' its limit.
#' A curve can be set to zero altogether: with three or more causes, or when one predicted incidence is
#' small against the excess of the others, its whole area is smaller than the area the others have to give
#' up. Its interval limits are then \code{NA}.
#' @section Assumptions and how to check them:
#' The change of the curves needs no assumption: it applies to any non-negative curves. The estimates and the
#' intervals are only as good as the models: check the proportionality of the subdistribution hazards
#' (\code{\link{ph_test}}, \code{\link{cum_resid_test}}) and the calibration (\code{\link{assess}}) of each
#' model. The intervals assume independent subjects (or clusters) and censoring as in \code{\link{fg}}, and
#' large samples.
#' @section Messages and common problems:
#' \describe{
#'   \item{"intervals need all models fitted to the same subjects"}{missing covariate values removed rows from
#'     one model only: fit every model on the same complete data.}
#'   \item{"confidence intervals are available only when every model is an fg() fit"}{use
#'     \code{interval = FALSE}, or fit every cause with \code{fg()}.}
#'   \item{"every cause may be given once only"}{name an argument by its cause (\code{"2" = fit}) to take one
#'     cause of a model that holds several.}
#'   \item{"tau must be a positive number not smaller than the largest of the times"}{raise \code{tau}.}
#' }
#' @section Works with:
#' The result answers \code{print}, \code{summary}, \code{as.data.frame}, \code{confint}, \code{plot},
#' \code{autoplot} and \code{\link{sx_references}}. It is not a fitted model: \code{coef}, \code{vcov},
#' \code{logLik}, \code{predict}, \code{residuals} and \code{nobs} stop with a message; use them on the fits.
#' The evaluators (\code{\link{assess}}, \code{\link{compare_models}}) do not take it.
#' @section Validation:
#' The closed form agrees with the solution of the quadratic programme to \eqn{10^{-15}}. Coverage of the
#' symmetric intervals was studied for two causes only (400 replications, \eqn{n} = 500 and 1500,
#' 96 settings): mean 94.1\%, minimum 90.3\% (the intervals of the separate incidences in the same runs:
#' mean 93.7\%, minimum 89.3\%), with 8 settings below the separate intervals by more than two standard
#' errors (1 to 2.5 percentage points). Under misspecified Fine-Gray models the integrated squared error
#' was 4 to 15\% smaller on average, and 16 to 34\% smaller among the subjects whose curves were changed.
#' The separate intervals of \code{predict(fit, se = TRUE)} for \code{fg()} come from the same influence
#' functions; they agree with the numerical infinitesimal jackknife, every estimate refitted, to
#' \eqn{10^{-10}} for all weighting options.
#'
#' Coverage of the 95\% intervals was studied by simulation with three causes, 500 and 1500 subjects and
#' all three Fine-Gray models misspecified (1000 replications; the target is the limit of the coherent
#' curves): the separate intervals covered 94.5\% on average (at least 93.4\%), the coherent intervals
#' 94.1\% on average and at least 89.5\%. The lowest values occur with 500 subjects at times where the
#' curve is cut in only about half of the samples; with 1500 subjects the lowest value was 92.5\%.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXCoherentCIF} with the slots \code{estimates} (one row per
#'   subject, cause and time: \code{cif}, \code{se}, \code{lower}, \code{upper} of the separate model and
#'   \code{coherent}, \code{coherent_lower}, \code{coherent_upper}), \code{levels} (subjects by causes),
#'   \code{removed} (the removed area of each subject; zero when nothing was changed), \code{kappa},
#'   \code{causes}, \code{times}, \code{tau}. Methods: \code{print}, \code{summary}, \code{as.data.frame},
#'   \code{confint}, \code{plot}, \code{autoplot}.
#' @section Interpreting the result:
#' A subject with a removed area of zero had coherent predictions already. A large removed area means that
#' the separate models disagree for that subject: the models should be checked (\code{\link{ph_test}},
#' \code{\link{cum_resid_test}}) before the risks are used. In the plot the dashed curves are those of the
#' separate models, the solid curves the coherent ones, and the dotted curve their total, which cannot
#' exceed one after the change.
#' @references
#' Austin PC, Putter H, Lee DS, Steyerberg EW (2022). Estimation of the absolute risk of cardiovascular
#'   disease and other events: issues with the use of multiple Fine-Gray subdistribution hazard models.
#'   Circulation: Cardiovascular Quality and Outcomes 15:e008368.
#'
#' Zarantonello EH (1971). Projections on convex sets in Hilbert space and spectral theory. In:
#'   Contributions to Nonlinear Functional Analysis, Academic Press, 237-424.
#'
#' Fang Z, Santos A (2019). Inference on directionally differentiable functions. Review of Economic Studies
#'   86:377-412.
#'
#' Hong H, Li J (2018). The numerical delta method. Journal of Econometrics 206:379-394.
#'
#' Zhang X, Zhang MJ, Fine J (2011). A proportional hazards regression model for the subdistribution with
#'   right censored and left truncated competing risks data. Statistics in Medicine 30:1933-1951.
#'
#' Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums of martingale-based
#'   residuals. Biometrika 80:557-572.
#'
#' All references: \code{sx_references("cif_coherent")}.
#' @seealso \code{\link{fg}}, \code{\link{csc}}, \code{\link{cif_plot}}
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.15 * exp(0.8 * d$x))
#' t2 <- rexp(n, 0.10 * exp(-0.5 * d$x))
#' cens <- runif(n, 0, 15)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
#' f1 <- fg(Event(time, status) ~ x, d, cause = 1)
#' f2 <- fg(Event(time, status) ~ x, d, cause = 2)
#' nd <- data.frame(x = c(0, 2.5))
#' res <- cif_coherent(f1, f2, newdata = nd, times = 1:12, B = 500, seed = 1)
#' res
#' summary(res)
#' plot(res, subject = 2)
#' ## the standard errors of one model alone
#' predict(f1, nd, times = c(3, 6), se = TRUE)
#' @export
cif_coherent <- function(..., newdata, times, tau = NULL, interval = NULL, level = 0.95, B = 2000L, gamma = 0.5, seed = NULL,
                         rng = c("R", "core"), threads = 1L) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  cl <- match.call()
  .check_threads(threads)
  args <- list(...)
  if (!length(args)) stop("cif_coherent() needs fitted models", call. = FALSE)
  nm <- names(args) %||% rep("", length(args))
  parts <- unlist(Map(.coherent_parts, args, nm), recursive = FALSE, use.names = FALSE)
  causes <- vapply(parts, `[[`, integer(1), "cause")
  if (length(causes) < 2L) stop("cif_coherent() needs the incidences of at least two causes", call. = FALSE)
  if (anyDuplicated(causes)) stop("every cause may be given once only; given: ", paste(causes, collapse = ", "), call. = FALSE)
  o <- order(causes); parts <- parts[o]; causes <- causes[o]
  if (missing(newdata) || !is.data.frame(newdata) || !nrow(newdata)) stop("newdata must be a data frame with at least one row", call. = FALSE)
  if (missing(times) || !is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times < 0))
    stop("times must be finite numbers that are not negative", call. = FALSE)
  times <- sort(unique(as.double(times)))
  if (is.null(tau)) tau <- max(times)
  if (!is.numeric(tau) || length(tau) != 1L || !isTRUE(is.finite(tau) && tau > 0 && tau >= max(times)))
    stop("tau must be a positive number not smaller than the largest of the times", call. = FALSE)
  is_fg <- vapply(parts, function(x) S7::S7_inherits(x$fit, FineGrayFit), logical(1))
  if (is.null(interval)) interval <- all(is_fg)
  if (!is.logical(interval) || length(interval) != 1L || is.na(interval)) stop("interval must be TRUE, FALSE or NULL", call. = FALSE)
  if (interval && !all(is_fg))
    stop("confidence intervals are available only when every model is an fg() fit without frailty(); use interval = FALSE for the point estimates", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level > 0 && level < 1)) stop("level must be a number between 0 and 1", call. = FALSE)
  nn <- nrow(newdata); K <- length(parts); nt <- length(times)
  seed <- .resolve_seed(seed, rng, need = interval)
  kappa <- NULL
  if (interval) {
    if (!is.numeric(B) || length(B) != 1L || !isTRUE(B >= 100 && B == round(B))) stop("B must be a whole number of at least 100", call. = FALSE)
    if (!is.numeric(gamma) || length(gamma) != 1L || !isTRUE(gamma > 0 && gamma < 1)) stop("gamma must be a number between 0 and 1", call. = FALSE)
    fits <- lapply(parts, `[[`, "fit")
    for (s in c("time", "status", "entry", "weights", "cluster"))
      if (!all(vapply(fits[-1L], function(f) identical(S7::prop(f, s), S7::prop(fits[[1L]], s)), logical(1))))
        stop("intervals need all models fitted to the same subjects: the ", s, " of the fits differ (missing values in the covariates of one model remove rows from it only)", call. = FALSE)
    r <- .coherent_fg_call(fits, newdata, times, tau, as.integer(B), seed, gamma, level, threads)
    lim <- .cif_limits(r$F, r$se, level)
    est <- list(cif = r$F, se = r$se, lower = lim$lower, upper = lim$upper, coherent = r$G, coherent_lower = r$lower,
                coherent_upper = r$upper)
    levels <- r$levels; removed <- r$removed; kappa <- r$kappa
  } else {
    used <- lapply(parts, function(x) if ("time" %in% S7::prop_names(x$fit)) x$fit@time)
    used <- as.double(c(times, unlist(used, use.names = FALSE)))
    ng <- 500L
    g <- .C(SX_cif_grid, length(used), used, as.double(tau), ng, out = double(length(used) + ng), m = integer(1), rc = integer(1),
            PACKAGE = "SurvX")
    .sx_rc(g$rc, "time grid")
    grid <- g$out[seq_len(g$m)]
    curves <- lapply(parts, .coherent_curve, newdata = newdata, grid = grid)
    A <- aperm(array(unlist(curves, use.names = FALSE), c(nn, length(grid), K)), c(2L, 3L, 1L))   # time fastest, then cause
    if (anyNA(A)) stop("a model gave missing predictions for newdata", call. = FALSE)
    r <- .C(SX_cif_project, as.integer(nn), as.integer(K), length(grid), grid, as.double(tau), as.double(A), nt, times,
            F = double(nn * K * nt), G = double(nn * K * nt), levels = double(nn * K), removed = double(nn), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "coherent cumulative incidences")
    na <- rep(NA_real_, nn * K * nt)
    est <- list(cif = r$F, se = na, lower = na, upper = na, coherent = r$G, coherent_lower = na, coherent_upper = na)
    levels <- r$levels; removed <- r$removed
  }
  df <- .df(c(list(subject = rep(seq_len(nn), each = K * nt), cause = rep(rep(causes, each = nt), times = nn),
                   time = rep(times, times = nn * K)), est))
  SurvXCoherentCIF(model_call = cl, settings = .sx_settings(), estimates = df,
                   levels = .matrix_rm(levels, nn, K, list(NULL, paste0("cause ", causes))), removed = removed, kappa = kappa,
                   causes = causes, models = vapply(parts, `[[`, "", "label"), times = times, tau = as.double(tau),
                   level = as.double(level), interval = interval, B = as.integer(if (interval) B else 0L),
                   gamma = as.double(gamma), n = as.integer(nn))
}

.coherent_changed <- function(x) .sx_cmp("gt", x@removed, 0)

S7::method(print, SurvXCoherentCIF) <- function(x, n = 12L, ...) {
  k <- length(which(.coherent_changed(x)))
  cat("Coherent cumulative incidences of", length(x@causes), "causes up to tau =", format(x@tau), "\n")
  cat("Models: ", paste0("cause ", x@causes, ": ", x@models, collapse = "; "), "\n", sep = "")
  cat(k, " of ", x@n, " subject(s) had incidences that add up to more than 1 and were changed\n", sep = "")
  if (x@interval) cat(format(100 * x@level), "% intervals (coherent: symmetric, ", x@B, " multiplier draws)\n", sep = "")
  else cat("No intervals\n")
  cat("\n")
  show <- utils::head(x@estimates, n)
  if (!x@interval) show <- show[c("subject", "cause", "time", "cif", "coherent")]
  print(format(show, digits = 4L), row.names = FALSE)
  if (nrow(x@estimates) > n) cat("...", nrow(x@estimates) - n, "more rows in as.data.frame()\n")
  invisible(x)
}

S7::method(summary, SurvXCoherentCIF) <- function(object, ...) {
  lv <- as.data.frame(object@levels, check.names = FALSE); names(lv) <- paste0("level.", object@causes)
  out <- data.frame(subject = seq_len(object@n), changed = .coherent_changed(object), removed_area = object@removed, lv)
  if (object@interval) out$kappa <- object@kappa
  out
}

S7::method(as.data.frame, SurvXCoherentCIF) <- function(x, row.names = NULL, optional = FALSE, ...) x@estimates

S7::method(confint, SurvXCoherentCIF) <- function(object, parm, level = object@level, ...) {
  if (!object@interval) stop("this result has no intervals (they need fg() fits and interval = TRUE)", call. = FALSE)
  if (!isTRUE(level == object@level)) stop("the intervals were computed at level ", object@level, "; call cif_coherent(level = ...) again", call. = FALSE)
  object@estimates[c("subject", "cause", "time", "coherent", "coherent_lower", "coherent_upper")]
}

.coherent_no <- function(what, why) { force(what); force(why); function(object, ...) stop(what, "() is not defined for coherent incidences: ", why, call. = FALSE) }
S7::method(coef, SurvXCoherentCIF) <- .coherent_no("coef", "the models are not changed; use coef() of each fit")
S7::method(vcov, SurvXCoherentCIF) <- .coherent_no("vcov", "the models are not changed; use vcov() of each fit")
S7::method(logLik, SurvXCoherentCIF) <- .coherent_no("logLik", "there is no likelihood")
S7::method(predict, SurvXCoherentCIF) <- .coherent_no("predict", "call cif_coherent() with the new data")
S7::method(residuals, SurvXCoherentCIF) <- .coherent_no("residuals", "use residuals() of each fit")
S7::method(nobs, SurvXCoherentCIF) <- .coherent_no("nobs", "use nobs() of each fit")
S7::method(formula, SurvXCoherentCIF) <- function(x, ...)
  stop("formula() is not defined for coherent incidences: use formula() of each fit", call. = FALSE)
S7::method(update, SurvXCoherentCIF) <- .coherent_no("update", "update the fits and call cif_coherent() again")
local({
  g <- S7::new_external_generic("stats", "model.matrix", "object")
  S7::method(g, SurvXCoherentCIF) <- .coherent_no("model.matrix", "use model.matrix() of each fit")
})

# what the figure of one subject shows; texts by .sx_override
.coherent_plot_data <- function(x, subject, title, subtitle, xlab, ylab, caption) {
  if (!is.numeric(subject) || length(subject) != 1L || !subject %in% seq_len(x@n))
    stop("subject must be one row number of newdata, from 1 to ", x@n, call. = FALSE)
  d <- x@estimates[x@estimates$subject == subject, ]
  nt <- length(x@times); K <- length(x@causes)
  total <- function(v) { M <- matrix(v, nt, K); .sx_cumsum_rows(M)[, K] }
  lb <- list(title = "Cumulative incidences made coherent", sub = paste0("Subject ", subject, ", horizon ", format(x@tau)),
             xlab = "Time", ylab = "Cumulative incidence")
  lb <- .sx_override(lb, title, subtitle, xlab, ylab)
  cap <- if (inherits(caption, "sx_auto"))
    paste0("Solid: coherent; dashed: separate models; dotted: totals",
           if (x@interval) paste0("; bands: ", format(100 * x@level), "% intervals of the coherent curves") else "") else caption
  list(d = d, total_sep = total(d$cif), total_coh = total(d$coherent), lb = lb, caption = cap)
}

S7::method(plot, SurvXCoherentCIF) <- function(x, subject = 1L, conf.int = TRUE, original = TRUE, total = TRUE, reference = TRUE,
                                               legend = TRUE, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                               caption = .sx_auto, col = NULL, lty = c(1, 2, 3), lwd = 2, ...) {
  .sx_check_args()
  p <- .coherent_plot_data(x, subject, title, subtitle, xlab, ylab, caption)
  K <- length(x@causes); tt <- x@times; type <- if (length(tt) > 1L) "s" else "p"
  col <- rep_len(col %||% .okabe_ito, K); lty <- rep_len(lty, 3L)
  ymax <- max(c(1, p$d$coherent_upper[conf.int], if (original) p$d$cif, if (total && original) p$total_sep), na.rm = TRUE)
  lab <- c(paste("Cause", x@causes), if (total) "Total (coherent)", if (total && original) "Total (separate)")
  leg_plan <- if (legend) .sx_legend_plan(lab, 0.85) else list(lines = 0)           # the legend sits below the panel, never over a curve
  op <- graphics::par(mar = c((if (is.null(p$caption)) 5 else 6.2) + leg_plan$lines, 4.6, 3.6, 1)); on.exit(graphics::par(op))
  .sx_canvas(list(...), range(c(0, tt)), c(0, ymax), type = "n", xlab = "", ylab = "", las = 1)
  .sx_mtext(p$lb$xlab, side = 1, line = 2.3); .sx_mtext(p$lb$ylab, side = 2, line = 3.2)
  .sx_title(p$lb$title, line = 1.9); .sx_mtext(p$lb$sub, side = 3, line = 0.5, cex = 0.85)
  .sx_mtext(p$caption, side = 1, line = 3.8, adj = 0, cex = 0.72, col = "grey25")      # the legend is anchored at the foot of the figure, the caption stands above it
  if (reference) graphics::abline(h = 1, col = "grey60", lty = 3)
  for (k in seq_len(K)) {
    d <- p$d[p$d$cause == x@causes[k], ]
    if (conf.int && x@interval) {
      xx <- if (length(tt) > 1L) rep(tt, each = 2L)[-1L] else tt
      step <- function(v) if (length(tt) > 1L) utils::head(rep(v, each = 2L), -1L) else v
      if (length(tt) > 1L) graphics::polygon(c(xx, rev(xx)), c(step(d$coherent_lower), rev(step(d$coherent_upper))),
                                              col = grDevices::adjustcolor(col[k], 0.18), border = NA)
      else graphics::segments(xx, d$coherent_lower, xx, d$coherent_upper, col = col[k])
    }
    if (original) graphics::lines(d$time, d$cif, type = type, col = col[k], lty = lty[2L], lwd = lwd, pch = 1)
    graphics::lines(d$time, d$coherent, type = type, col = col[k], lty = lty[1L], lwd = lwd, pch = 16)
  }
  if (total) {
    if (original) graphics::lines(tt, p$total_sep, type = type, col = "grey55", lty = lty[3L], lwd = lwd, pch = 1)
    graphics::lines(tt, p$total_coh, type = type, col = "black", lty = lty[3L], lwd = lwd, pch = 16)
  }
  if (legend) .sx_legend_below(lab, cex = 0.85, lwd = lwd, col = c(col, if (total) "black", if (total && original) "grey55"),
                               lty = c(rep(lty[1L], K), if (total) lty[3L], if (total && original) lty[3L]))
  invisible(x)
}

S7::method(autoplot, SurvXCoherentCIF) <- function(object, subject = 1L, conf.int = TRUE, original = TRUE, total = TRUE,
                                                   reference = TRUE, legend = TRUE, title = .sx_auto, subtitle = .sx_auto,
                                                   xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, col = NULL,
                                                   lty = c(1, 2, 3), lwd = 0.9, ...) {
  .sx_check_args()
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  p <- .coherent_plot_data(object, subject, title, subtitle, xlab, ylab, caption)
  x <- object; K <- length(x@causes); tt <- x@times; nt <- length(tt)
  col <- rep_len(col %||% .okabe_ito, K); lty <- rep_len(lty, 3L)
  series <- paste("Cause", x@causes)
  d <- p$d; d$series <- factor(paste("Cause", d$cause), levels = c(series, "Total (coherent)", "Total (separate)"))
  cols <- stats::setNames(c(col, "black", "grey55"), c(series, "Total (coherent)", "Total (separate)"))
  geom <- if (nt > 1L) ggplot2::geom_step else ggplot2::geom_point
  line <- function(data, y, type) {
    a <- list(mapping = ggplot2::aes(x = .data$time, y = .data[[y]], colour = .data$series), data = data)
    if (nt > 1L) a <- c(a, list(linetype = type, linewidth = lwd))
    do.call(geom, a)
  }
  g <- ggplot2::ggplot()
  if (reference) g <- g + ggplot2::geom_hline(yintercept = 1, colour = "grey60", linetype = 3)
  if (conf.int && x@interval) {
    if (nt > 1L) {                                    # step-shaped band: every value held until the next time
      i <- unlist(lapply(seq_len(K), function(k) utils::head(rep((k - 1L) * nt + seq_len(nt), each = 2L), -1L)))
      j <- unlist(lapply(seq_len(K), function(k) rep((k - 1L) * nt + seq_len(nt), each = 2L)[-1L]))
      band <- data.frame(time = d$time[j], lo = d$coherent_lower[i], hi = d$coherent_upper[i], series = d$series[i])
      band <- band[is.finite(band$lo) & is.finite(band$hi), ]
      g <- g + ggplot2::geom_ribbon(ggplot2::aes(x = .data$time, ymin = .data$lo, ymax = .data$hi, fill = .data$series),
                                    data = band, alpha = 0.18, show.legend = FALSE)
    } else g <- g + ggplot2::geom_linerange(ggplot2::aes(x = .data$time, ymin = .data$coherent_lower, ymax = .data$coherent_upper,
                                                         colour = .data$series), data = d)
  }
  if (original) g <- g + line(d, "cif", lty[2L])
  g <- g + line(d, "coherent", lty[1L])
  if (total) {
    tot <- function(v, s) data.frame(time = tt, value = v, series = factor(s, levels = levels(d$series)))
    g <- g + line(tot(p$total_coh, "Total (coherent)"), "value", lty[3L])
    if (original) g <- g + line(tot(p$total_sep, "Total (separate)"), "value", lty[3L])
  }
  g + ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::labs(x = p$lb$xlab, y = p$lb$ylab, title = p$lb$title, subtitle = p$lb$sub, caption = p$caption) +
    ggplot2::expand_limits(x = 0, y = c(0, 1)) + ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = if (legend) "top" else "none")
}
