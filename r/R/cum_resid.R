# Cumulative-residual checks of a directcif() fit. Li, Scheike & Zhang (2015), Lifetime Data Anal 21:197-218, sec. 2.1 (score
# process in time, supremum test by Gaussian multipliers), extended to the parametric joint likelihood (ADR-030, project rule 10(c));
# multiplier device: Lin, Wei & Ying (1993), Biometrika 80:557, as stated in Li et al. (2015). Core: core/include/survcore/cum_resid.hpp.

#' Cumulative-residual check of a direct parametric model of the cumulative incidence
#'
#' Checks a \code{\link{directcif}} fit by cumulative sums of its counting-process residuals. The score process over time
#' shows whether the effect of a covariate is the same throughout the follow-up; the cumulative residuals over a covariate
#' or over the linear predictor show whether the functional form is right; the omnibus process combines time and covariate.
#' The supremum of each process gives a test with the null distribution simulated by zero-mean Gaussian multipliers.
#'
#' \strong{Use it when} a joint or weighted \code{\link{directcif}} fit is to be checked for effects that change with time
#' (\code{type = "time"}, one coefficient at a time and all the coefficients of a cause together), for a nonlinear effect
#' of a continuous covariate (\code{type = "covariate"}), for a linear predictor that does not fit
#' (\code{type = "link"}), or for either at once (\code{type = "omnibus"}), and a plot of the observed process against
#' simulated ones is wanted.
#'
#' \strong{Use something else when} the model is a Fine-Gray model (\code{\link{ph_test}}), the question is whether the
#' link of the generalized odds rate family is proportional hazards or proportional odds (\code{\link{link_test}}), or the
#' model is fitted with \code{estimation = "constrained"} (its likelihood has no counting-process residual to cumulate; the
#' function stops and says so).
#'
#' @param fit a \code{\link{directcif}} fit with \code{estimation = "joint"} or \code{"weighted"} and exact (not interval-censored) times.
#' @param type \code{"time"} (the score process over time, one process per regression coefficient), \code{"covariate"} (the
#'   residuals of each cause cumulated over the values of each continuous covariate, that is a covariate with more than two
#'   distinct values), \code{"link"} (the residuals of each cause cumulated over its linear predictor, offset included) or
#'   \code{"omnibus"} (the residuals cumulated over time and over each continuous covariate).
#' @param B number of multiplier realisations (default 1000).
#' @param seed,rng whole-number seed and generator, \code{"R"} or \code{"core"}; \code{rng = "core"} needs a seed and leaves
#'   R's generator alone (as \code{\link{aj}}).
#' @param max_grid largest number of time points at which the process is evaluated (the distinct event times, all but the
#'   last, thinned to equally spaced order statistics when there are more); default 200.
#' @param nkeep number of simulated processes kept for the plot (default 20); it does not change the test.
#' @param max_grid_t \code{type = "omnibus"} only: largest number of time points (the event times of the cause, thinned to
#'   equally spaced order statistics, plus the last follow-up time); default 20. For \code{"covariate"}, \code{"link"} and
#'   \code{"omnibus"}, \code{max_grid} is the largest number of covariate values at which the process is evaluated.
#'
#' @details
#' The score process of the joint likelihood accumulated to time \eqn{t} is the score of the likelihood of the data censored
#' administratively at \eqn{t}. The process of the regression coefficients \eqn{\beta} is the efficient score, the score with the part that the
#' other parameters \eqn{\psi} of the model (baseline, link) explain removed: \eqn{U_\beta(t) - H_{\beta\psi} H_{\psi\psi}^{-1} U_\psi(t)}
#' (the terms of Lin and Wei 1989, sec. 1), as the score of the Fine-Gray model, in which the baseline is eliminated. The test therefore does not depend on
#' the origin or the unit of a covariate or of time. Coefficient \eqn{j} has the process \eqn{U_j(t)}, standardised by \eqn{\{I^{-1}_{jj}\}^{1/2}}
#' (Li et al. 2015, sec. 2.1). Its distribution under the model is approximated by
#' \eqn{\sum_i W_i(t) V_i} with \eqn{V_i} standard normal (one per cluster when \code{cluster()} is used) and
#' \eqn{W_i(t) = a_i(t) - J(t) H^{-1} a_i(\infty)}, \eqn{a_i} the subject scores, \eqn{J(t)} the information accumulated to
#' \eqn{t} and \eqn{H} the information of the fit, with the same part removed. The statistic of a coefficient is \eqn{\sup_t |U_j(t)|}; for a cause it is
#' \eqn{\sup_t \sum_j |U_j(t)|} over its regression coefficients. The p-value is \eqn{(1 + \#\{b^* \ge b\})/(B + 1)}.
#' The processes over a covariate or the linear predictor are \eqn{B(z) = \sum_i w_i 1\{x_i \le z\} (N_{ik} - \Lambda_{ik})},
#' with \eqn{N_{ik}} the indicator that subject \eqn{i} failed from cause \eqn{k}, \eqn{\Lambda_{ik}} the integral, from the
#' entry time to the end of follow-up, of the cause-specific hazard \eqn{f_k/(1 - \sum_j F_j)} implied by the fit, and
#' \eqn{x_i} the covariate or the linear predictor; the omnibus process is \eqn{B(t, z)} with the residual cumulated to time
#' \eqn{t}. Their independent terms are \eqn{W_i(t, z) = w_i 1\{x_i \le z\}\{N_{ik}(t) - \Lambda_{ik}(t)\} + D(t, z)^\top H^{-1} a_i(\infty)},
#' \eqn{D(t, z)} the derivative of \eqn{B(t, z)} with respect to the parameters; the statistic is \eqn{\sup |B|} over the grid
#' (no standardisation) and the p-value the same \eqn{(1 + \#\{b^* \ge b\})/(B + 1)}. For the linear predictor the derivative
#' of the indicator through the estimated coefficients is left out; its expectation is zero under the model (Lin, Wei and Ying
#' 1993). The integral of the hazard has no closed form for two or more causes; it is computed by adaptive Gauss-Legendre
#' quadrature (a panel and its two halves agree to 1e-8, relative; the sum of the halves is used, whose error is about 1e-12).
#' For \code{estimation = "weighted"} the process is that of the weighted counting-process likelihood of the fit: the rows of a
#' subject with a competing event stay in the risk set after the event with the weight \eqn{G(s)/G(T_i)} (or the weights of the
#' entry models), the residual of a subject is \eqn{v_i\{N_i(t) - \Lambda_i(t)\}} with \eqn{\Lambda = -\log(1 - F)} of the cause
#' of interest and the rows after \eqn{t} are dropped, the weights being kept as fitted. The independent terms add to
#' the joint ones the effect of each subject on the estimated censoring and entry weights (the Kaplan-Meier estimates per censoring
#' group, the Cox models of \code{censoring} and \code{truncation}): the derivative of the process with respect to the case weight
#' of the subject with every estimated weight recomputed (infinitesimal jackknife of Zhang, Zhang and Fine 2011, appendix B; the
#' same device as the analytic variance of the fit). A fit made with \code{censoring_grid} is checked with its exact weights, as
#' its analytic variance. For \code{type = "time"} the terms of the estimated weights are computed in blocks of time points, so a very
#' large \code{max_grid} costs time rather than memory. The paper treats the semiparametric Fine-Gray model, whose weighted
#' estimating equation is the one of the weighted fit; its use for the parametric model, joint or weighted, and the efficient score are extensions
#' (ADR-030, ADR-040) validated numerically and by simulation (section Validation).
#'
#' \code{plot(x, term, cause, col, lwd, paths, reference, ...)}: \code{paths = FALSE} omits the simulated paths and \code{reference = FALSE}
#' the zero line; every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it; \code{main} is the earlier name of \code{title}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{CumResidTest} with \code{print}, \code{summary}, \code{plot} and
#'   \code{as.data.frame}. Its \code{table} has, for \code{type = "time"}, one row per regression coefficient and one row
#'   \code{"all"} per cause with several; for the other types one row per cause and continuous covariate (\code{"link"}: one
#'   per cause, \code{term} \code{"linear predictor"}): \code{cause}, \code{term}, \code{stat} (the supremum), \code{p}. For
#'   \code{type = "time"} the slots \code{grid}, \code{observed} (a matrix of the standardised processes) and \code{simulated}
#'   hold the processes; for the other types \code{observed} is a list with one record per process (\code{cause}, \code{term},
#'   \code{grid_t}, \code{grid_z}, \code{observed} with the variance of the process as attribute \code{"var"}, and
#'   \code{simulated}).
#'
#' @section Interpreting:
#' A small p-value says that the cumulative score of the coefficient drifts more than the model allows: its effect is not
#' constant over time. The plot shows where: a path of the observed process that leaves the cloud of the simulated paths
#' marks the period. With many coefficients read the row \code{"all"} first. A large p-value does not prove constancy.
#' For \code{type = "covariate"} and \code{"link"} a small p-value says that the residuals do not average to zero along the
#' covariate (or the linear predictor): a path that rises and falls marks a nonlinear effect, and the covariate value where it
#' peaks shows where the fit is worst; adding a transformation of the covariate is the usual remedy. The omnibus process reacts to
#' either kind of misfit and says less about which; use the other types to locate it. The processes over a covariate are not
#' defined for a binary or categorical covariate, and for those the function names the situation and stops.
#'
#' @section Assumptions:
#' Independent censoring given the covariates (the joint likelihood is the likelihood of the counting processes of the causes;
#' the weighted estimator needs the model for the censoring distribution of the fit, groups or Cox model, to be right),
#' independent subjects or clusters, a correct model otherwise.
#'
#' @section Messages:
#' \describe{
#'   \item{"cum_resid_test() takes a directcif() fit"}{another object was given; for a Fine-Gray model use \code{ph_test()}.}
#'   \item{"... is available for estimation = \"joint\" and \"weighted\""}{a constrained fit was given; its likelihood has no
#'     counting-process residual to cumulate.}
#'   \item{"the estimated censoring and entry weights could not be differentiated"}{weighted fit: a weight that is zero or
#'     undefined (for example a competing event after which the censoring distribution has no mass); check the weights of the fit.}
#'   \item{"the fit did not converge"}{an estimate that is not a solution cannot be checked; see the warning of the fit.}
#'   \item{"the model has no covariates"}{there is no effect to check.}
#'   \item{"no coefficient or process of the test has the term", "cause ... was not tested"}{\code{plot()}: \code{term} and \code{cause} are values of the
#'     table of the test.}
#'   \item{"interval-censored"}{the process needs exact event times.}
#'   \item{"no continuous covariate"}{\code{type = "covariate"} or \code{"omnibus"} needs a covariate with more than two
#'     distinct values; use \code{type = "time"} or \code{"link"}.}
#'   \item{"cause-specific hazard ... is not defined"}{the fitted incidences of the causes add to 1 or more for some
#'     subject, so the hazard implied by the model does not exist; as for the score process over time, the function does
#'     not repair the fit.}
#' }
#'
#' @section Works with:
#' \code{\link{directcif}} joint and weighted fits with any baseline, link, entry times, case weights, strata, offsets,
#' time-varying effects and clusters, and, for the weighted fit, censoring groups, a Cox model for the censoring time and
#' a Cox model for the entry time (\code{censoring_strata}, \code{censoring}, \code{truncation}, \code{entry_weights}).
#' \code{as.data.frame} returns the table; \code{\link{sx_references}(x)} gives the sources.
#'
#' @section Validation:
#' The independent terms \eqn{W_i(t)} were compared with the numerical infinitesimal jackknife (central differences of the
#' process of the refitted model with the case weight of one subject changed by \eqn{\pm 10^{-4}}; plain, with entry times and
#' with clusters): the variances of the processes agree to \eqn{8.4 \times 10^{-10}} relative at worst. Under a correct model
#' (Gompertz proportional subdistribution hazards for two causes, 1000 data sets of 500 draws) the 5\% test rejected 3.3 and 3.2\%
#' of the fits for the two causes at \eqn{n} = 100, 4.9 and 3.8\% at \eqn{n} = 300, and 5.8 and 5.8\% at \eqn{n} = 1000 (500 data
#' sets). Against an effect of the covariate on cause 1 that changes sign with time, it rejected 19, 56 and 99\% for cause 1; the
#' coefficient of the other cause, whose incidence is correctly specified, was rejected in 4, 6 and 21\% (the misfit of cause 1
#' reaches the shared likelihood). On the same data the time-covariate test of \code{\link{ph_test}} of a \code{\link{fg}}
#' fit rejected 68\% against 62\% (200 data sets) at \eqn{n} = 300, with 4.5 and 5.5\% under the null. For the processes over a covariate, over the linear predictor and the omnibus statistic, the independent terms agree with the numerical jackknife to \eqn{1.2 \times 10^{-9}} and the cause-specific hazard integral with \code{integrate()} to \eqn{2 \times 10^{-10}}. With 400 data sets of 100 draws and 300 multiplier draws the 5\% tests rejected 3.0, 2.8 and 3.2\% of the fits for cause 1 (covariate, link, omnibus) and 3.2, 3.2 and 3.0\% for cause 2 under the correct model, so they are slightly conservative at this size; against a quadratic term in the covariate of cause 1 they rejected 18.8, 19.1 and 7.5\% for cause 1 and 3.5, 3.0 and 3.5\% for cause 2.
#' For the weighted estimator (plain, case weights, entry times with both kinds of entry weights, censoring groups, a Cox model
#' for the censoring time, Cox models for censoring and entry, clusters, offset; \code{n} = 80, central differences of the refitted
#' model) the variances of the processes of all four types agree with the jackknife to \eqn{4 \times 10^{-9}} relative at worst;
#' the observed score process agrees with the central-difference score of weighted rows built independently from the Kaplan-Meier
#' estimate of the censoring distribution to \eqn{7 \times 10^{-10}} and the residual process over a covariate to \eqn{5 \times 10^{-15}}.
#' With 300 multiplier draws, \code{type = "covariate"}, \code{"link"} and \code{"omnibus"} of a joint fit rejected 4.5, 4.5 and 5.0\% of
#' 200 data sets of 1000 draws under the correct model for cause 1 (5.4, 5.4 and 3.6\% at \eqn{n} = 300, 500 sets) and, against
#' the quadratic term, 42, 42 and 19\% at \eqn{n} = 300 and 92, 92 and 75\% at \eqn{n} = 1000. Only the omnibus statistic
#' detects the time-varying effect (65\% at \eqn{n} = 1000, against 11.5\% for the processes over the covariate). With 1000 further data sets of 1000
#' draws under the correct model the 5\% tests rejected 5.6, 5.6 and 5.1\% (cause 1) and 5.5, 5.1 and 6.1\% (cause 2) of the fits,
#' so the earlier 10\% for the omnibus statistic of cause 2 was sampling variation. The cause that is correctly specified
#' was rejected up to 23\% under the time-varying effect of the other cause at \eqn{n} = 1000: in a joint fit the
#' misspecified cause shifts the coefficient of the other (limit -0.344 against the true -0.3 at \eqn{n} = 200000, -0.316 under
#' the null), so that rejection reflects a different estimand and not a fault of the test; to test one cause alone, use the
#' weighted estimator. The weighted fits (the
#' cause of interest only) rejected 3.5 to 5.6\% under the null at \eqn{n} = 100, 300 and 1000, and 92\% (covariate, link) and 71\%
#' (omnibus) against the quadratic term at \eqn{n} = 1000. Elapsed time with 1000 multiplier draws at \eqn{n} = 3000: joint
#' fit, 0.6 s (covariate), 2.8 s (omnibus); weighted fit, 0.9 s and 3.6 s.
#' No other package has these tests for a parametric model of the cumulative incidence. \code{mets::gofFG} has the score process over time of the
#' semiparametric Fine-Gray model: with a weighted fit and a spline baseline, 12 data sets of 500 (6 with an effect that changes with time) gave p-values within
#' 0.05 of each other, 0.17 to 0.96 under the model and below 0.001 otherwise. Without competing events the observed processes agree with an independent
#' implementation in Python to \eqn{2 \times 10^{-12}} and the p-values within the simulation error.
#'
#' @references
#' Li J, Scheike TH, Zhang MJ (2015). Checking Fine and Gray subdistribution hazards model with cumulative sums of residuals.
#' Lifetime Data Analysis 21:197-218.
#'
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American
#' Statistical Association 84:1074-1078.
#'
#' Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums of martingale-based residuals. Biometrika
#' 80:557-572.
#'
#' Full list: \code{sx_references("cum_resid_test")}.
#'
#' @seealso \code{\link{directcif}}, \code{\link{link_test}}, \code{\link{ph_test}}.
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' x <- rnorm(n)
#' t1 <- rexp(n, 0.2 * exp(0.5 * x)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8)
#' time <- pmin(t1, t2, cens)
#' d <- data.frame(time = time, x = x, status = ifelse(time == cens, 0L, ifelse(time == t1, 1L, 2L)))
#' fit <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH")
#' cum_resid_test(fit, B = 200, seed = 1, rng = "core")
#' # functional form of the covariate, link function and all processes together
#' cum_resid_test(fit, type = "covariate", B = 200, seed = 1, rng = "core")
#' cum_resid_test(fit, type = "omnibus", B = 200, seed = 1, rng = "core")
#' # the weighted estimator: the same four processes, with the estimated censoring weights
#' # accounted for
#' fw <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH",
#'                 estimation = "weighted")
#' cum_resid_test(fw, type = "time", B = 200, seed = 1, rng = "core")
#' @export
cum_resid_test <- function(fit, type = c("time", "covariate", "link", "omnibus"), B = 1000L, seed = NULL,
                           rng = c("R", "core"), max_grid = 200L, nkeep = 20L, max_grid_t = 20L) {
  .sx_check_args()
  type <- match.arg(type); rng <- match.arg(rng)
  if (!S7::S7_inherits(fit, DirectCIFFit))
    stop("cum_resid_test() takes a directcif() fit (an object of class '", class(fit)[1L], "' was given); for a Fine-Gray ",
         "model use ph_test()", call. = FALSE)
  if (!fit@estimation %in% c("joint", "weighted"))
    stop("cum_resid_test() is available for estimation = \"joint\" and \"weighted\" (the fit has estimation = \"", fit@estimation,
         "\"); the likelihood of the constrained model has no counting-process residual to cumulate", call. = FALSE)
  if (!isTRUE(fit@converged))
    stop("cum_resid_test(): the fit did not converge, so its estimate cannot be checked", call. = FALSE)
  if (!is.null(fit@interval))
    stop("cum_resid_test(): the fit has interval-censored times; the process needs exact event times", call. = FALSE)
  if (length(B) != 1L || !is.numeric(B) || !is.finite(B) || B < 100 || B != round(B))
    stop("B must be a whole number of at least 100", call. = FALSE)
  if (length(max_grid) != 1L || !is.numeric(max_grid) || max_grid < 2 || max_grid != round(max_grid))
    stop("max_grid must be a whole number of at least 2", call. = FALSE)
  if (ncol(fit@X) == 0L) stop("cum_resid_test(): the model has no covariates, so there is no effect to check", call. = FALSE)
  nkeep <- min(as.integer(nkeep), as.integer(B))
  sd0 <- .resolve_seed(seed, rng, need = TRUE); .sx_seed_used <- sd0
  if (type != "time" && (length(max_grid_t) != 1L || !is.numeric(max_grid_t) || max_grid_t < 2 || max_grid_t != round(max_grid_t)))
    stop("max_grid_t must be a whole number of at least 2", call. = FALSE)
  if (fit@estimation == "weighted") return(.cumres_weighted(fit, type, B, sd0, as.integer(max_grid), as.integer(max_grid_t), nkeep))
  inp <- .dc_joint_inputs(fit)
  f <- inp$f; lay <- inp$lay; O <- inp$O; clu <- inp$clu
  n <- fit@n; p <- ncol(fit@X); K <- fit@K
  nv <- if (is.null(lay$V)) 0L else ncol(lay$V)
  th <- fit@coefficients
  P <- length(th)
  idx <- fit@index
  isb <- idx$role == "beta"
  causes <- sort(unique(idx$cause[isb]))
  group <- rep(-1L, P)
  for (g in seq_along(causes)) if (sum(isb & idx$cause == causes[g]) > 1L) group[isb & idx$cause == causes[g]] <- g - 1L
  G <- max(group) + 1L
  mg <- as.integer(max_grid)
  if (type != "time") {
    if (length(max_grid_t) != 1L || !is.numeric(max_grid_t) || max_grid_t < 2 || max_grid_t != round(max_grid_t))
      stop("max_grid_t must be a whole number of at least 2", call. = FALSE)
    return(.cumres_resid(fit, type, inp, B, sd0, mg, as.integer(max_grid_t), nkeep, causes))
  }
  r <- .with_seed(sd0, .C("SX_direct_cumres_time", as.integer(n), as.integer(p), as.integer(K),
          as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry), as.double(f$time),
          as.integer(f$status), .rm(f$X),
          as.integer(!is.null(fit@weights)), if (is.null(fit@weights)) double(1) else as.double(fit@weights),
          as.integer(!is.null(O)), if (is.null(O)) double(1) else .rm(O),
          as.integer(nv), if (nv) .rm(lay$V) else double(1), if (nv) as.integer(t(lay$vuse)) else integer(1),
          as.integer(fit@alpha_free), as.double(fit@alpha_value), as.integer(fit@base_code), as.integer(fit@n_knots),
          as.double(unlist(fit@knots)), as.double(th),
          as.integer(!is.null(clu)), if (is.null(clu)) integer(1) else as.integer(clu), as.integer(if (is.null(clu)) 0L else max(clu) + 1L),
          mg, as.integer(group), as.integer(G), as.integer(B), 0L, as.integer(nkeep),
          m = integer(1), grid = double(mg), obs = double(mg * P), sd = double(P), sup = double(P), pval = double(P),
          supg = double(max(G, 1L)), pvalg = double(max(G, 1L)), sims = double(max(nkeep, 1L) * mg * P), var = double(mg * P), rc = integer(1),
          use_r = as.integer(!.seed_core(sd0)), seed = as.double(sd0), NAOK = TRUE, PACKAGE = "SurvX"))
  if (r$rc == -3L) stop("cum_resid_test(): fewer than three distinct event times", call. = FALSE)
  if (r$rc == -4L) stop("cum_resid_test(): the information matrix of the fit is not positive definite", call. = FALSE)
  if (r$rc == -5L) stop("cum_resid_test(): the likelihood of the data censored at some event time is not defined for this fit: the fitted cumulative ",
       "incidences of the causes add to more than 1 for some subject before that time, so the all-cause hazard implied by the model ",
       "is not defined there. Check the sum of the fitted incidences (cif_plot()) and refit with a model whose incidences add to ",
       "at most 1", call. = FALSE)
  .sx_rc(r$rc, "cum_resid_test")
  m <- r$m
  nm <- names(th)
  obs <- matrix(r$obs[seq_len(m * P)], m, P, byrow = TRUE, dimnames = list(NULL, nm))
  sims <- if (nkeep > 0L) array(r$sims[seq_len(nkeep * m * P)], c(P, m, nkeep))[, , , drop = FALSE] else NULL
  # layout of sims in the core: realisation b, time g, parameter a at (b * m + g) * P + a
  if (!is.null(sims)) { sims <- aperm(sims, c(2L, 1L, 3L)); dimnames(sims) <- list(NULL, nm, NULL) }
  attr(obs, "var") <- matrix(r$var[seq_len(m * P)], m, P, byrow = TRUE, dimnames = list(NULL, nm))
  tab <- data.frame(cause = idx$cause[isb], term = idx$term[isb], stat = r$sup[isb], p = r$pval[isb], stringsAsFactors = FALSE)
  for (g in seq_len(G))
    tab <- rbind(tab, data.frame(cause = causes[g], term = "all", stat = r$supg[g], p = r$pvalg[g], stringsAsFactors = FALSE))
  tab <- tab[order(tab$cause, tab$term == "all"), , drop = FALSE]
  rownames(tab) <- NULL
  CumResidTest(settings = .sx_settings(), table = tab, type = type, estimation = fit@estimation, B = as.integer(B), grid = r$grid[seq_len(m)], observed = obs,
               simulated = if (is.null(sims)) array(numeric(0), c(0L, 0L, 0L)) else sims, sd = stats::setNames(r$sd, nm), index = idx)
}

# data and modifiers of a weighted fit in the layout of the core (as .directcif_weighted builds them)
.dc_weighted_inputs <- function(fit) {
  f <- .frame_of(fit, FALSE)
  f[c("offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster")] <-
    list(fit@offset, fit@offset_terms, fit@strata, fit@strata_levels, fit@strata_vars, fit@cluster)
  cause <- fit@interest
  nb <- length(.base_names(fit@baseline[1L], fit@n_knots[1L]))
  lay <- .dc_vlayout(f, fit@baseline[1L], nb, .dc_tvc_weighted(fit@tvc$spec, cause, fit@baseline[1L]))
  ov <- .off_total(f$offset, if (is.null(fit@cause_offset)) NULL else fit@cause_offset[[cause]])
  clu <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  list(f = f, lay = lay, O = if (is.null(ov)) NULL else as.double(ov), clu = clu)
}

# the arguments of the model of a weighted fit in the order of the core functions sc_directcif_cumres_*_w
.cumres_w_args <- function(fit, inp) {
  f <- inp$f; lay <- inp$lay; O <- inp$O; clu <- inp$clu
  nv <- if (is.null(lay$V)) 0L else ncol(lay$V)
  pc <- if (is.null(fit@cens_z)) 0L else ncol(fit@cens_z)
  pt <- if (is.null(fit@trunc_z)) 0L else ncol(fit@trunc_z)
  list(as.integer(fit@n), as.integer(ncol(fit@X)), 1L, as.integer(fit@interest),
       as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry), as.double(f$time), as.integer(f$status), .rm(f$X),
       as.integer(!is.null(fit@weights)), if (is.null(fit@weights)) double(1) else as.double(fit@weights),
       as.integer(!is.null(O)), if (is.null(O)) double(1) else O,
       as.integer(nv), if (nv) .rm(lay$V) else double(1), if (nv) as.integer(t(lay$vuse)) else integer(1),
       as.integer(fit@alpha_free), as.double(fit@alpha_value), as.integer(fit@base_code), as.integer(fit@n_knots),
       as.double(unlist(fit@knots)),
       as.integer(!is.null(fit@cens_group)), if (is.null(fit@cens_group)) integer(1) else as.integer(fit@cens_group),
       as.integer(pc > 0L), as.integer(pc), if (pc) .rm(fit@cens_z) else double(1), as.integer(pt), if (pt) .rm(fit@trunc_z) else double(1),
       as.integer(identical(fit@entry_weights, "geskus")), 500L, 1e-10, as.double(fit@coefficients),
       as.integer(!is.null(clu)), if (is.null(clu)) integer(1) else as.integer(clu), as.integer(if (is.null(clu)) 0L else max(clu) + 1L))
}

.cumres_w_stop <- function(rc, fit, type) {
  if (rc == -3L) stop("cum_resid_test(type = \"", type, "\"): the fit has fewer than three events of the cause of interest, or ",
                      "the covariate has fewer than three distinct values", call. = FALSE)
  if (rc == -4L) stop("cum_resid_test(): the information matrix of the fit is not positive definite", call. = FALSE)
  if (rc == -5L) stop("cum_resid_test(): the likelihood of the weighted fit could not be evaluated for the process, or the estimated ",
       "censoring and entry weights could not be differentiated (a weight that is zero or undefined); check the weights of the fit",
       call. = FALSE)
  if (rc == -8L) stop("cum_resid_test(): this combination of censoring groups and entry times is not supported by the fit either",
       call. = FALSE)
  .sx_rc(rc, "cum_resid_test")
}

# the four processes for the weighted estimator: the process of the weighted counting-process likelihood, with the effect of the
# estimated weights on the null distribution (ADR-030, stage 3)
.cumres_weighted <- function(fit, type, B, sd0, mg, mgt, nkeep) {
  inp <- .dc_weighted_inputs(fit)
  th <- fit@coefficients; P <- length(th); idx <- fit@index
  isb <- idx$role == "beta"
  kc <- fit@interest
  a <- .cumres_w_args(fit, inp)
  nm <- names(th)
  if (type == "time") {
    group <- rep(-1L, P)
    if (sum(isb) > 1L) group[isb] <- 0L
    G <- max(group) + 1L
    r <- .with_seed(sd0, do.call(.C, c(list("SX_direct_cumres_time_w"), a,
          list(mg, as.integer(group), as.integer(G), as.integer(B), 0L, as.integer(nkeep),
               m = integer(1), grid = double(mg), obs = double(mg * P), sd = double(P), sup = double(P), pval = double(P),
               supg = double(max(G, 1L)), pvalg = double(max(G, 1L)), sims = double(max(nkeep, 1L) * mg * P), var = double(mg * P),
               rc = integer(1), use_r = as.integer(!.seed_core(sd0)), seed = as.double(sd0), NAOK = TRUE, PACKAGE = "SurvX"))))
    .cumres_w_stop(r$rc, fit, type)
    m <- r$m
    obs <- matrix(r$obs[seq_len(m * P)], m, P, byrow = TRUE, dimnames = list(NULL, nm))
    sims <- if (nkeep > 0L) aperm(array(r$sims[seq_len(nkeep * m * P)], c(P, m, nkeep)), c(2L, 1L, 3L)) else NULL
    if (!is.null(sims)) dimnames(sims) <- list(NULL, nm, NULL)
    attr(obs, "var") <- matrix(r$var[seq_len(m * P)], m, P, byrow = TRUE, dimnames = list(NULL, nm))
    tab <- data.frame(cause = idx$cause[isb], term = idx$term[isb], stat = r$sup[isb], p = r$pval[isb], stringsAsFactors = FALSE)
    for (g in seq_len(G)) tab <- rbind(tab, data.frame(cause = kc, term = "all", stat = r$supg[g], p = r$pvalg[g], stringsAsFactors = FALSE))
    tab <- tab[order(tab$cause, tab$term == "all"), , drop = FALSE]
    rownames(tab) <- NULL
    return(CumResidTest(settings = .sx_settings(), table = tab, type = type, estimation = fit@estimation, B = as.integer(B), grid = r$grid[seq_len(m)], observed = obs,
                        simulated = if (is.null(sims)) array(numeric(0), c(0L, 0L, 0L)) else sims, sd = stats::setNames(r$sd, nm), index = idx))
  }
  p <- ncol(fit@X)
  cn <- colnames(fit@X)
  if (is.null(cn)) cn <- paste0("x", seq_len(p))
  cols <- if (type == "link") 0L else {
    ok <- which(vapply(seq_len(p), function(j) length(unique(fit@X[, j])) > 2L, logical(1L)))
    if (!length(ok))
      stop("cum_resid_test(type = \"", type, "\"): the model has no continuous covariate (a covariate with more than two distinct ",
           "values); the process over a covariate is defined for continuous covariates. Use type = \"time\" or \"link\"", call. = FALSE)
    ok
  }
  recs <- list(); tab <- NULL
  for (j in cols) {
    r <- .with_seed(sd0, do.call(.C, c(list("SX_direct_cumres_resid_w"), a,
          list(as.integer(type == "link"), as.integer(max(j - 1L, 0L)), as.integer(type == "omnibus"), mgt, mg, as.integer(B), 0L, as.integer(nkeep),
               mt = integer(1), mz = integer(1), grid_t = double(mgt + 1L), grid_z = double(mg), obs = double((mgt + 1L) * mg), sup = double(1),
               pval = double(1), sims = double(max(nkeep, 1L) * (mgt + 1L) * mg), var = double((mgt + 1L) * mg), rc = integer(1),
               use_r = as.integer(!.seed_core(sd0)), seed = as.double(sd0), NAOK = TRUE, PACKAGE = "SurvX"))))
    .cumres_w_stop(r$rc, fit, type)
    mt <- r$mt; mz <- r$mz
    term <- if (type == "link") "linear predictor" else cn[j]
    obs <- matrix(r$obs[seq_len(mt * mz)], mt, mz, byrow = TRUE)
    attr(obs, "var") <- matrix(r$var[seq_len(mt * mz)], mt, mz, byrow = TRUE)
    sims <- if (nkeep > 0L) aperm(array(r$sims[seq_len(nkeep * mt * mz)], c(mz, mt, nkeep)), c(2L, 1L, 3L)) else NULL
    recs[[length(recs) + 1L]] <- list(cause = kc, term = term, grid_t = r$grid_t[seq_len(mt)], grid_z = r$grid_z[seq_len(mz)],
                                      observed = obs, simulated = sims)
    tab <- rbind(tab, data.frame(cause = kc, term = term, stat = r$sup, p = r$pval, stringsAsFactors = FALSE))
  }
  rownames(tab) <- NULL
  CumResidTest(settings = .sx_settings(), table = tab, type = type, estimation = fit@estimation, B = as.integer(B), grid = numeric(0), observed = recs,
               simulated = NULL, sd = numeric(0), index = idx)
}

# Cumulative residuals over a covariate, over the linear predictor, or the omnibus process (type "covariate", "link", "omnibus").
.cumres_resid <- function(fit, type, inp, B, sd0, mg, mgt, nkeep, causes) {
  f <- inp$f; lay <- inp$lay; O <- inp$O; clu <- inp$clu
  n <- fit@n; p <- ncol(fit@X); K <- fit@K
  nv <- if (is.null(lay$V)) 0L else ncol(lay$V)
  th <- fit@coefficients
  idx <- fit@index
  cn <- colnames(fit@X)
  if (is.null(cn)) cn <- paste0("x", seq_len(p))
  cols <- if (type == "link") 0L else {
    ok <- which(vapply(seq_len(p), function(j) length(unique(fit@X[, j])) > 2L, logical(1L)))
    if (!length(ok))
      stop("cum_resid_test(type = \"", type, "\"): the model has no continuous covariate (a covariate with more than two distinct ",
           "values); the process over a covariate is defined for continuous covariates. Use type = \"time\" or \"link\"", call. = FALSE)
    ok
  }
  recs <- list(); tab <- NULL
  mgz <- mg
  for (kc in causes) for (j in cols) {
    nk <- if (type == "omnibus") nkeep else nkeep
    r <- .with_seed(sd0, .C("SX_direct_cumres_resid", as.integer(n), as.integer(p), as.integer(K),
          as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry), as.double(f$time),
          as.integer(f$status), .rm(f$X),
          as.integer(!is.null(fit@weights)), if (is.null(fit@weights)) double(1) else as.double(fit@weights),
          as.integer(!is.null(O)), if (is.null(O)) double(1) else .rm(O),
          as.integer(nv), if (nv) .rm(lay$V) else double(1), if (nv) as.integer(t(lay$vuse)) else integer(1),
          as.integer(fit@alpha_free), as.double(fit@alpha_value), as.integer(fit@base_code), as.integer(fit@n_knots),
          as.double(unlist(fit@knots)), as.double(th),
          as.integer(!is.null(clu)), if (is.null(clu)) integer(1) else as.integer(clu), as.integer(if (is.null(clu)) 0L else max(clu) + 1L),
          as.integer(kc), as.integer(type == "link"), as.integer(max(j - 1L, 0L)), as.integer(type == "omnibus"), mgt, mgz,
          as.integer(B), 0L, as.integer(nk),
          mt = integer(1), mz = integer(1), grid_t = double(mgt + 1L), grid_z = double(mgz), obs = double((mgt + 1L) * mgz), sup = double(1),
          pval = double(1), sims = double(max(nk, 1L) * (mgt + 1L) * mgz), var = double((mgt + 1L) * mgz), rc = integer(1),
          use_r = as.integer(!.seed_core(sd0)), seed = as.double(sd0), NAOK = TRUE, PACKAGE = "SurvX"))
    nm <- if (type == "link") "linear predictor" else cn[j]
    if (r$rc == -3L) stop("cum_resid_test(type = \"", type, "\"): cause ", kc, " has fewer than three events, or ", nm,
                          " has fewer than three distinct values", call. = FALSE)
    if (r$rc == -4L) stop("cum_resid_test(): the information matrix of the fit is not positive definite", call. = FALSE)
    if (r$rc == -5L) stop("cum_resid_test(): the cause-specific hazard of cause ", kc, " is not defined for this fit: the fitted cumulative ",
         "incidences of the causes add to 1 or more for some subject, so the hazard implied by the model is not defined there. ",
         "Check the sum of the fitted incidences (cif_plot()) and refit with a model whose incidences add to at most 1", call. = FALSE)
    .sx_rc(r$rc, "cum_resid_test")
    mt <- r$mt; mz <- r$mz
    obs <- matrix(r$obs[seq_len(mt * mz)], mt, mz, byrow = TRUE)
    attr(obs, "var") <- matrix(r$var[seq_len(mt * mz)], mt, mz, byrow = TRUE)
    sims <- if (nk > 0L) array(r$sims[seq_len(nk * mt * mz)], c(mz, mt, nk)) else NULL
    if (!is.null(sims)) sims <- aperm(sims, c(2L, 1L, 3L))
    recs[[length(recs) + 1L]] <- list(cause = kc, term = nm, grid_t = r$grid_t[seq_len(mt)], grid_z = r$grid_z[seq_len(mz)],
                                      observed = obs, simulated = sims)
    tab <- rbind(tab, data.frame(cause = kc, term = nm, stat = r$sup, p = r$pval, stringsAsFactors = FALSE))
  }
  rownames(tab) <- NULL
  CumResidTest(settings = .sx_settings(), table = tab, type = type, estimation = fit@estimation, B = as.integer(B), grid = numeric(0), observed = recs,
               simulated = NULL, sd = numeric(0), index = idx)
}

S7::method(print, CumResidTest) <- function(x, ...) {
  if (x@type != "time") return(.print_cumres_resid(x))
  cat("Cumulative-residual check of a direct parametric model of the cumulative incidence (Li, Scheike and Zhang 2015)\n")
  cat("Score process over time, supremum test, ", x@B, " multiplier realisations, ", length(x@grid), " time points; ",
      x@estimation, " fit\n\n", sep = "")
  df <- data.frame(cause = x@table$cause, term = x@table$term, sup = .num(x@table$stat, 3L), p = .pval(x@table$p),
                   stringsAsFactors = FALSE)
  cat(.table_lines(df), sep = "\n")
  bad <- x@table[!is.na(x@table$p) & x@table$p < 0.05, , drop = FALSE]
  cat("\n", if (nrow(bad)) paste0("Reading: evidence of an effect that changes with time for ",
        paste0(ifelse(bad$term == "all", paste0("all coefficients of cause ", bad$cause), paste0(bad$term, " (cause ", bad$cause, ")")), collapse = ", "),
        " (p < 0.05); plot() shows when.")
      else "Reading: no evidence of an effect that changes with time (all p >= 0.05).", "\n", sep = "")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}
.print_cumres_resid <- function(x) {
  what <- switch(x@type, covariate = "Cumulative residuals over each continuous covariate", link = "Cumulative residuals over the linear predictor",
                 omnibus = "Omnibus process over time and each continuous covariate")
  cat("Cumulative-residual check of a direct parametric model of the cumulative incidence (Li, Scheike and Zhang 2015)\n")
  cat(what, ", supremum test, ", x@B, " multiplier realisations; ", x@estimation, " fit\n\n", sep = "")
  df <- data.frame(cause = x@table$cause, term = x@table$term, sup = .num(x@table$stat, 3L), p = .pval(x@table$p), stringsAsFactors = FALSE)
  cat(.table_lines(df), sep = "\n")
  bad <- x@table[!is.na(x@table$p) & x@table$p < 0.05, , drop = FALSE]
  msg <- switch(x@type, covariate = "a functional form of the covariate that the model does not capture", link = "a link or linear form that does not fit",
                omnibus = "a functional form or an effect that changes with time")
  cat("\n", if (nrow(bad)) paste0("Reading: evidence of ", msg, " for ", paste0(bad$term, " (cause ", bad$cause, ")", collapse = ", "),
        " (p < 0.05); plot() shows where.")
      else "Reading: no evidence of misfit (all p >= 0.05).", "\n", sep = "")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}
S7::method(summary, CumResidTest) <- function(object, ...) object
S7::method(as.data.frame, CumResidTest) <- function(x, ...) x@table
# the simulated paths of one process as a matrix, one column per path (also when a single path was kept)
.cumres_paths <- function(a, margin, at) {
  d <- dim(a)
  if (margin == 1L) matrix(a[at, , ], d[2L], d[3L]) else matrix(a[, at, ], d[1L], d[3L])
}
.cumres_subtitle <- function(type)
  paste0("Cumulative residuals over the ", if (type == "link") "linear predictor" else "covariate", if (type == "omnibus") " at the last time of the omnibus process",
         " (solid) against simulated null paths (dashed)")
# every requested term and cause must exist
.cumres_known <- function(terms, causes, term, cause, what) {
  bad <- if (!is.null(term)) setdiff(term, terms)
  if (length(bad)) stop(what, ": no coefficient or process of the test has the term ", paste(bad, collapse = ", "), "; terms: ",
                        paste(unique(terms), collapse = ", "), call. = FALSE)
  bad <- if (!is.null(cause)) setdiff(cause, causes)
  if (length(bad)) stop(what, ": cause ", paste(bad, collapse = ", "), " was not tested; causes: ", paste(unique(causes), collapse = ", "), call. = FALSE)
}

S7::method(plot, CumResidTest) <- function(x, term = NULL, cause = NULL, col = "#0072B2", lwd = 2, paths = TRUE, reference = TRUE,
                                           title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                           main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  tx <- list(title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, caption = caption)
  if (x@type != "time") return(.plot_cumres_resid(x, term, cause, col, lwd, paths, reference, tx, cex, ...))
  idx <- x@index
  sel <- which(idx$role == "beta")
  .cumres_known(idx$term[sel], idx$cause[sel], term, cause, "plot()")
  if (!is.null(cause)) sel <- sel[idx$cause[sel] %in% cause]
  if (!is.null(term)) sel <- sel[idx$term[sel] %in% term]
  if (!length(sel)) stop("plot(): no coefficient matches term and cause", call. = FALSE)
  nr <- ceiling(length(sel) / ceiling(sqrt(length(sel))))
  lb <- .sx_text_set(list(title = NULL, sub = "Observed score process (solid) against simulated null paths (dashed): the observed path should stay inside the bundle",
                          xlab = "Time", ylab = "Standardised score process"), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption)
  many <- length(sel) > 6L                             # many panels: small margins, the axis titles written once
  op <- graphics::par(mfrow = c(nr, ceiling(length(sel) / nr)), cex = cex, mar = if (many) c(2, 2.4, 2, 0.6) else c(4.5, 4.5, 2.6, 1))
  on.exit(graphics::par(op))
  .sx_outer_open(lb)
  if (many) graphics::par(oma = graphics::par("oma") + c(1.4, 1.4, 0, 0))
  for (j in sel) {
    y <- x@observed[, j]
    sm <- if (length(x@simulated)) .cumres_paths(x@simulated, 2L, j) else NULL
    rg <- range(c(y, sm), na.rm = TRUE)
    .sx_canvas(list(...), x@grid, y, type = "n", ylim = rg, xlab = if (many || is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (many || is.null(lb$ylab)) "" else lb$ylab,
                   main = .sx_wrap_label(paste0(idx$term[j], " (cause ", idx$cause[j], ")"), 26L), font.main = 1, cex.main = 1)
    if (paths && !is.null(sm)) for (b in seq_len(ncol(sm))) graphics::lines(x@grid, sm[, b], col = grDevices::adjustcolor("grey50", 0.6), lty = 2)
    graphics::lines(x@grid, y, col = col, lwd = lwd)
    if (reference) graphics::abline(h = 0, lty = 3, col = "grey40")
  }
  if (many) {
    .sx_mtext(lb$xlab, side = 1, outer = TRUE, line = 0.1, cex = 0.85)
    .sx_mtext(lb$ylab, side = 2, outer = TRUE, line = 0.1, cex = 0.85)
  }
  .sx_outer_close(lb)
  invisible(x)
}

.plot_cumres_resid <- function(x, term, cause, col, lwd, paths, reference, tx, cex, ...) {
  recs <- x@observed
  .cumres_known(vapply(recs, `[[`, "", "term"), vapply(recs, function(r) r$cause, 0), term, cause, "plot()")
  keep <- vapply(recs, function(r) (is.null(cause) || r$cause %in% cause) && (is.null(term) || r$term %in% term), logical(1L))
  recs <- recs[keep]
  if (!length(recs)) stop("plot(): no process matches term and cause", call. = FALSE)
  nr <- ceiling(length(recs) / ceiling(sqrt(length(recs))))
  lb <- .sx_text_set(list(title = NULL, sub = .cumres_subtitle(x@type),
                          xlab = NULL, ylab = "Cumulative residual"), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption)
  op <- graphics::par(mfrow = c(nr, ceiling(length(recs) / nr)), cex = cex, mar = c(4.5, 4.5, 2.6, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb)
  for (r in recs) {
    nt <- length(r$grid_t)
    if (nt > 1L) {   # omnibus: the process over covariate at the end of follow-up (last time) against its simulated paths
      y <- r$observed[nt, ]
      sm <- if (!is.null(r$simulated)) .cumres_paths(r$simulated, 1L, nt) else NULL
    } else {
      y <- r$observed[1L, ]
      sm <- if (!is.null(r$simulated)) .cumres_paths(r$simulated, 1L, 1L) else NULL
    }
    zl <- if (inherits(tx$xlab, "sx_auto")) NULL else (lb$xlab %||% "")
    rg <- range(c(y, sm), na.rm = TRUE)
    .sx_canvas(list(...), r$grid_z, y, type = "n", ylim = rg, xlab = if (is.null(zl)) r$term else zl,
                   ylab = if (is.null(lb$ylab)) "" else lb$ylab,
                   main = .sx_wrap_label(paste0(r$term, " (cause ", r$cause, ")"), 26L), font.main = 1,
                   cex.main = 1)
    if (paths && !is.null(sm)) for (b in seq_len(ncol(sm))) graphics::lines(r$grid_z, sm[, b], col = grDevices::adjustcolor("grey50", 0.6), lty = 2, type = "s")
    graphics::lines(r$grid_z, y, col = col, lwd = lwd, type = "s")
    if (reference) graphics::abline(h = 0, lty = 3, col = "grey40")
  }
  .sx_outer_close(lb)
  invisible(x)
}
