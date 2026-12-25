# Test of the link of a directcif() fit: H0 alpha_k = 0 (proportional subdistribution hazards) or alpha_k = 1 (proportional
# odds) inside the generalized odds-rate model, for each cause whose alpha was estimated. Jeong & Fine (2007), sec. 3, eq. (3.5)
# (alpha unrestricted, so both nulls are interior points and every statistic is chi-square with 1 df per cause) and sec. 5,
# eq. (5.3) (Wald; "likelihood ratio and score tests may also be utilized"); the three statistics for a subset of the
# parameters: Klein & Moeschberger (2003), sec. 8.5, eq. (8.5.1)-(8.5.3); robust Wald and score: Lin & Wei (1989), sec. 1.
# docs/STEP8_DIRECT_CHECKS_DESIGN.md, Q1 (b).

#' Test of the link of a direct parametric model of the cumulative incidence
#'
#' Tests whether the generalized odds-rate link of a \code{\link{directcif}} fit can be replaced by proportional
#' subdistribution hazards (\eqn{\alpha_k = 0}) or by proportional odds (\eqn{\alpha_k = 1}), for every cause whose
#' \eqn{\alpha_k} was estimated (\code{link = "GOR"}), and for all of them together.
#'
#' \strong{Use it when} a model was fitted with \code{link = "GOR"} and the question is whether the simpler and more
#' easily interpreted PH link (subdistribution hazard ratios, as \code{\link{fg}}) or PO link (odds ratios of the
#' cumulative incidence) describes the data as well.
#'
#' \strong{Use something else when} the model was fitted with a fixed link (refit it with \code{link = "GOR"} first);
#' the model is the constrained model of \code{directcif(estimation = "constrained")}, which has no \eqn{\alpha}; the
#' question is about the baseline family (compare fits with \code{AIC()}); the question is whether the effect of a
#' covariate changes over time in a semi-parametric model (\code{\link{ph_test}} of an \code{\link{fg}} fit).
#'
#' @param fit a \code{\link{directcif}} fit with \code{estimation = "joint"} or \code{"weighted"} in which at least one
#'   cause has \code{link = "GOR"}.
#' @param null \code{"PH"} (default; \eqn{\alpha_k = 0}) or \code{"PO"} (\eqn{\alpha_k = 1}).
#'
#' @details
#' In the generalized odds-rate model of Jeong & Fine (2007, eq. 3.5) \eqn{\alpha_k} may take any real value, so
#' \eqn{\alpha_k = 0} and \eqn{\alpha_k = 1} are interior points of the parameter space and every statistic has a
#' chi-square distribution with one degree of freedom per tested cause under the null hypothesis (no boundary
#' correction applies). For each cause with an estimated \eqn{\alpha_k}, and for all such causes together when there
#' are several, the function reports:
#' \describe{
#'   \item{Wald}{\eqn{(\hat\alpha_k - \alpha_0)^2 / \mathrm{var}(\hat\alpha_k)}, the square of \eqn{Z_k} of Jeong &
#'     Fine (2007, eq. 5.3), with the variance of the fit (model-based, robust, or the \code{"ipcw"} variance of a
#'     weighted fit); for several causes the quadratic form of Klein & Moeschberger (2003, eq. 8.5.1).}
#'   \item{Likelihood ratio}{\eqn{2\{\ell(\hat\theta) - \ell(\tilde\theta)\}} with \eqn{\tilde\theta} the fit with
#'     \eqn{\alpha_k} fixed at \eqn{\alpha_0} (eq. 8.5.2); joint fits with the model-based variance only.}
#'   \item{Score}{the score of the model with \eqn{\alpha_k} free, evaluated at \eqn{\tilde\theta} (eq. 8.5.3); with a
#'     robust variance (\code{robust = TRUE} or \code{cluster()}), the robust score test of Lin & Wei (1989, sec. 1),
#'     with the scores summed within clusters and, for several causes together, the quadratic form of the vector of
#'     scores (an extension of the one-parameter, independent-subject form of the source, validated numerically and by
#'     simulation; see section Validation). Joint fits only.}
#' }
#' The restricted fit \eqn{\tilde\theta} keeps every other part of the model (baseline families, knots, entry times,
#' case weights, strata, offsets, time-varying effects, the constraint) and starts from the full estimate.
#'
#' @return An S7 object of class \code{LinkTest} with \code{print}, \code{summary} and \code{as.data.frame}. Its
#'   \code{table} has one row per tested cause (and a row \code{"all"} for several causes): \code{cause}, \code{alpha}
#'   (estimate), \code{se}, \code{null} (\eqn{\alpha_0}), \code{df}, \code{wald}, \code{p_wald}, \code{lr},
#'   \code{p_lr}, \code{score}, \code{p_score}, \code{score_type} (\code{"model"}, \code{"robust"} or \code{NA}),
#'   \code{converged} (whether the restricted fit converged). Statistics that do not apply are \code{NA}.
#'
#' @section Interpreting:
#' A small p-value is evidence against the simpler link for that cause: keep \code{link = "GOR"}, or report the effects
#' on the scale of the chosen link with this caveat. A large p-value does not prove the simpler link; it says that the
#' data do not distinguish it from the generalized odds-rate model, and the simpler link may then be preferred for its
#' interpretation. In large samples the three statistics agree. When they disagree, rely on the likelihood ratio test:
#' in simulations (section Validation) it kept the 5\% level best, while the model-based score test rejected too often
#' for a cause with few events (up to 13\% at \eqn{n} = 300 and 11\% at \eqn{n} = 600, 7\% at \eqn{n} = 2000).
#'
#' @section Assumptions:
#' The parametric model with \eqn{\alpha_k} free is correct (for the model-based tests) or at least the estimating
#' equations are unbiased (robust Wald and score). Subjects (or clusters) are independent. The likelihood ratio test
#' needs the full likelihood, so it is not given for weighted fits or with a robust variance.
#'
#' @section Messages:
#' \describe{
#'   \item{"link_test() takes a directcif() fit"}{another object was given.}
#'   \item{"the constrained model has no link parameter alpha"}{\code{estimation = "constrained"}: compare models with
#'     \code{AIC()} instead.}
#'   \item{"no cause of the fit has an estimated alpha"}{refit with \code{link = "GOR"} for the causes to test.}
#'   \item{"the fit did not converge"}{the estimate of \eqn{\alpha} of a fit that did not converge cannot be tested; try
#'     another baseline, start values or \code{estimation = "weighted"}.}
#'   \item{"the fit with alpha fixed ... did not converge"}{a warning: the likelihood ratio and score statistics of that
#'     row are \code{NA} and the Wald test is still given.}
#' }
#'
#' @section Works with:
#' \code{\link{directcif}} fits (\code{estimation = "joint"} with any baseline, interval censoring, entry times,
#' weights, strata, offsets, time-varying effects, robust variance and clusters; \code{estimation = "weighted"}, Wald
#' test only). Refused: constrained fits, fits without an estimated \eqn{\alpha}, and every other model class.
#' \code{as.data.frame} returns the table; \code{\link{sx_references}(x)} gives the sources.
#'
#' @section Validation:
#' The Wald statistic equals the square of \eqn{Z_k} computed from \code{coef()} and \code{vcov()}; the likelihood ratio
#' statistic equals twice the difference of \code{logLik()} of the two fits; the score statistic was compared with a
#' score and information computed by numerical differentiation of the log-likelihood in independent R code (fourth-order
#' differences; agreement between \eqn{10^{-6}} and \eqn{2 \times 10^{-4}} relative, the limit of the differences; the robust score to \eqn{10^{-7}}). No other package tests
#' the link of this model; the likelihood ratio statistic agrees with the likelihood maximised by an independent Python program to
#' \eqn{5 \times 10^{-12}}. The Wald statistic does not depend on the origin or the unit of a covariate or of time. Size and power were estimated by simulation from the joint model of two causes (1000
#' replicates per setting, \code{validation/directcif_link_test/mc_size.R}): at the 5\% level the Wald test rejected
#' 3.6 to 6.7\% and the likelihood ratio test 4.3 to 7.7\% under the null for \eqn{n} = 300 to 2000; the model-based
#' score test 5.5 to 13.3\%, decreasing with \eqn{n}; the robust score test (also with clusters and for both causes together) 0.3 to 5.4\%: conservative at \eqn{n} = 300,
#' 3.9 to 5.4\% at \eqn{n} = 2000.
#'
#' @references
#' Jeong JH, Fine JP (2007). Parametric regression on cumulative incidence function. Biostatistics 8:184-196.
#'
#' Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer.
#'
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American
#' Statistical Association 84:1074-1078.
#'
#' Full list: \code{sx_references("link_test")}.
#'
#' @seealso \code{\link{directcif}}, \code{\link{fg}}, \code{\link{ph_test}}, \code{\link{aj}}, \code{\link{cum_resid_test}}.
#'
#' @examples
#' ## data from the joint model: Gompertz baselines with plateaus, F_1 proportional odds
#' ## (alpha = 1), F_2 proportional subdistribution hazards; the rest never fail
#' set.seed(1)
#' n <- 500
#' x <- rbinom(n, 1, 0.5)
#' # inverse of u(t) = tau (e^(rho t) - 1) / rho
#' tm <- function(u, rho, tau) log1p(rho * u / tau) / rho
#' e1 <- exp(0.6 * x); e2 <- exp(-0.3 * x)
#' F1inf <- 1 - 1 / (1 + e1 * 0.4 / 0.5); F2inf <- 1 - exp(-e2 * 0.3 / 0.6)
#' v <- runif(n); c1 <- v < F1inf; c2 <- !c1 & v < F1inf + F2inf
#' time <- rep(Inf, n)
#' time[c1] <- tm(v[c1] / ((1 - v[c1]) * e1[c1]), -0.5, 0.4)
#' time[c2] <- tm(-log1p(-(v[c2] - F1inf[c2])) / e2[c2], -0.6, 0.3)
#' cens <- runif(n, 0, 8)
#' d <- data.frame(time = pmin(time, cens), x = x, status = ifelse(time <= cens, ifelse(c1, 1, 2), 0))
#' fit <- directcif(Event(time, status) ~ x, d, link = "GOR")
#' link_test(fit)                 # H0: proportional subdistribution hazards
#' link_test(fit, null = "PO")    # H0: proportional odds
#' @export
link_test <- function(fit, null = c("PH", "PO")) {
  .sx_check_args()
  null <- match.arg(null)
  if (!S7::S7_inherits(fit, DirectCIFFit))
    stop("link_test() takes a directcif() fit (an object of class '", class(fit)[1L], "' was given); it tests the link ",
         "parameter alpha of the generalized odds-rate model", call. = FALSE)
  if (fit@estimation == "constrained")
    stop("link_test(): the constrained model has no link parameter alpha; compare constrained fits with AIC()", call. = FALSE)
  free <- which(fit@alpha_free == 1L)
  if (!length(free))
    stop("link_test(): no cause of the fit has an estimated alpha; refit with link = \"GOR\" for the causes to test", call. = FALSE)
  if (!isTRUE(fit@converged))
    stop("link_test(): the fit did not converge, so its estimate of alpha and its tests cannot be used; see the warning of ",
         "summary(fit), and try another baseline, start values (init) or estimation = \"weighted\"", call. = FALSE)
  a0 <- if (null == "PH") 0 else 1
  idx <- fit@index
  th <- fit@coefficients
  P <- length(th)
  weighted <- fit@estimation == "weighted"
  causes <- if (weighted) fit@interest else free
  apos <- if (weighted) which(idx$role == "alpha") else vapply(free, function(k) which(idx$role == "alpha" & idx$cause == k), integer(1))
  rob <- !weighted && isTRUE(fit@robust)
  variance <- if (weighted) fit@diagnostics$variance %||% "ipcw" else if (rob) "robust" else "model"
  sets <- as.list(seq_along(causes))
  if (length(causes) > 1L) sets <- c(sets, list(seq_along(causes)))
  inp <- if (weighted) NULL else .dc_joint_inputs(fit)
  notes <- character(0)
  rows <- lapply(sets, function(s) {
    wd <- .lt_wald(P, th, fit@vcov, apos[s], a0)
    out <- list(cause = if (length(s) > 1L) "all" else as.character(causes[s]),
                alpha = if (length(s) > 1L) NA_real_ else unname(th[apos[s]]),
                se = if (length(s) > 1L) NA_real_ else .sx_ew("sqrt", fit@vcov[apos[s], apos[s]]),
                null = a0, df = length(s), wald = wd[1L], p_wald = wd[2L], lr = NA_real_, p_lr = NA_real_,
                score = NA_real_, p_score = NA_real_, score_type = NA_character_, converged = NA)
    if (weighted) return(out)
    rf <- .lt_restricted(fit, inp, free[s], a0)
    if (is.null(rf)) {
      warning("link_test(): the fit with alpha fixed at ", a0, " for cause ", paste(free[s], collapse = ", "),
              " did not converge; the likelihood ratio and score statistics of that row are NA", call. = FALSE)
      out$converged <- FALSE
      return(out)
    }
    out$converged <- TRUE
    if (!rob) {
      lr <- .sx_lr(fit@loglik, rf@loglik, length(s))
      out$lr <- lr$stat; out$p_lr <- lr$p
    }
    {
      thf <- stats::setNames(numeric(P), names(th))
      thf[names(rf@coefficients)] <- rf@coefficients
      thf[apos[s]] <- a0
      sc <- .lt_score(fit, inp, thf, apos[s], rob)
      out$score <- sc[1L]; out$p_score <- sc[2L]; out$score_type <- if (rob) "robust" else "model"
    }
    out
  })
  tab <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  rownames(tab) <- NULL
  if (weighted) notes <- c(notes, "weighted fit (no likelihood): Wald test only")
  if (rob) notes <- c(notes, "robust variance: no likelihood ratio test")
  LinkTest(table = tab, null = null, estimation = fit@estimation, variance = variance, notes = notes)
}

# Wald statistic and p-value of H0: theta[pos] = a0 (core sc_wald_subset)
.lt_wald <- function(P, th, V, pos, a0) {
  r <- .C("SX_wald_subset", as.integer(P), as.double(th), as.double(t(V)), as.integer(length(pos)), as.integer(pos - 1L),
          as.double(rep_len(a0, length(pos))), stat = double(1), p = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L || r$rc == -2L) return(c(NA_real_, NA_real_))
  .sx_rc(r$rc, "link_test (Wald)")
  c(r$stat, r$p)
}

# data and modifiers of a joint fit in the layout of the core (as .refit_direct and .directcif_core build them)
.dc_joint_inputs <- function(fit) {
  f <- .frame_of(fit, FALSE)
  f[c("offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster")] <-
    list(fit@offset, fit@offset_terms, fit@strata, fit@strata_levels, fit@strata_vars, fit@cluster)
  nb <- vapply(seq_len(fit@K), function(k) length(.base_names(fit@baseline[k], fit@n_knots[k])), integer(1))
  lay <- .dc_vlayout(f, fit@baseline, nb, fit@tvc$spec)
  O <- .dc_offset_matrix(f$offset, fit@cause_offset, fit@n, fit@K)
  clu <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  list(f = f, lay = lay, O = O, clu = clu)
}

# the joint fit with alpha fixed at a0 for the causes ks, every other part of the model kept; NULL when it fails or does not
# converge. Start: the full estimate without the fixed alphas.
.lt_restricted <- function(fit, inp, ks, a0, max_iter = 500L, tol = 1e-10) {
  links <- lapply(seq_len(fit@K), function(k) .link_arg(fit, k))
  for (k in ks) links[[k]] <- a0
  drop <- which(fit@index$role == "alpha" & fit@index$cause %in% ks)
  init <- unname(fit@coefficients[-drop])
  kn <- if (any(fit@baseline == "spline")) fit@knots else NULL
  mods <- list(w = fit@weights, robust = isTRUE(fit@robust),
               co = list(values = fit@cause_offset, formulas = fit@cause_offset_formulas), tvc = fit@tvc$spec)
  rf <- tryCatch(.directcif_core(fit@model_call, inp$f, fit@baseline, links, "joint", 1L, "logistic", 3L, kn, fit@constraint, 0L,
                                 init, max_iter, tol, mods = mods), error = function(e) NULL)
  if (is.null(rf) || !isTRUE(rf@converged) || !is.finite(rf@loglik)) return(NULL)
  rf
}

# score statistic at the restricted estimate thf (parameters of the full model) for the parameters pos (core
# sc_directcif_score_test)
.lt_score <- function(fit, inp, thf, pos, robust) {
  f <- inp$f; lay <- inp$lay; O <- inp$O; clu <- inp$clu
  n <- fit@n; p <- ncol(fit@X); K <- fit@K
  nv <- if (is.null(lay$V)) 0L else ncol(lay$V)
  r <- .C("SX_direct_score_test", as.integer(n), as.integer(p), as.integer(K),
          as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry), as.double(f$time),
          as.integer(!is.null(f$time2)), if (is.null(f$time2)) double(1) else as.double(f$time2), as.integer(f$status), .rm(f$X),
          as.integer(!is.null(fit@weights)), if (is.null(fit@weights)) double(1) else as.double(fit@weights),
          as.integer(!is.null(O)), if (is.null(O)) double(1) else .rm(O),
          as.integer(nv), if (nv) .rm(lay$V) else double(1), if (nv) as.integer(t(lay$vuse)) else integer(1),
          as.integer(fit@alpha_free), as.double(fit@alpha_value), as.integer(fit@base_code), as.integer(fit@n_knots),
          as.double(unlist(fit@knots)), as.double(thf), as.integer(length(pos)), as.integer(pos - 1L), as.integer(robust),
          as.integer(!is.null(clu)), if (is.null(clu)) integer(1) else as.integer(clu), as.integer(if (is.null(clu)) 0L else max(clu) + 1L),
          loglik = double(1), stat = double(1), p = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L || r$rc == -5L) return(c(NA_real_, NA_real_))
  .sx_rc(r$rc, "link_test (score)")
  c(r$stat, r$p)
}

S7::method(print, LinkTest) <- function(x, ...) {
  cat("Test of the link of a direct parametric model of the cumulative incidence (Jeong and Fine 2007)\n")
  cat("H0: alpha = ", if (x@null == "PH") "0 (proportional subdistribution hazards)" else "1 (proportional odds)",
      " against the generalized odds-rate model; ", x@estimation, " fit, ", x@variance, " variance\n\n", sep = "")
  t <- x@table
  df <- data.frame(cause = t$cause, alpha = .num(t$alpha), se = .num(t$se), df = t$df,
                   wald = .num(t$wald, 2L), p = .pval(t$p_wald), lr = .num(t$lr, 2L), p. = .pval(t$p_lr),
                   score = .num(t$score, 2L), p.. = .pval(t$p_score), stringsAsFactors = FALSE)
  names(df) <- c("cause", "alpha", "se", "df", "Wald", "p", "LR", "p", "score", "p")
  cat(.table_lines(df), sep = "\n")
  if (length(x@notes)) cat("\n", paste0("Note: ", x@notes, "\n"), sep = "")
  pr <- t$p_lr; pr[is.na(pr)] <- t$p_wald[is.na(pr)]
  lab <- if (x@null == "PH") "proportional subdistribution hazards" else "proportional odds"
  bad <- t$cause[!is.na(pr) & pr < 0.05]
  one <- setdiff(bad, "all")
  where <- c(if (length(one)) paste0("cause ", paste(one, collapse = ", ")), if ("all" %in% bad) "all tested causes together")
  cat("\n", if (length(bad)) paste0("Reading: evidence against ", lab, " for ", paste(where, collapse = " and for "),
                                    " (p < 0.05; likelihood ratio test where given, else Wald); keep the generalized ",
                                    "odds-rate link there.")
      else paste0("Reading: no evidence against ", lab, " (all p >= 0.05); the simpler link may be used."), "\n", sep = "")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}
S7::method(summary, LinkTest) <- function(object, ...) object
S7::method(plot, LinkTest) <- function(x, ...)
  stop("plot() is not defined for the result of link_test(), which is a table of tests; compare the fitted incidences ",
       "with cif_plot() of the fits with each link", call. = FALSE)
S7::method(as.data.frame, LinkTest) <- function(x, ...) x@table
