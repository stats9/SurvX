# model_scan(): fit a set of candidate models to one data set and compare them on criteria that
# are valid for the comparison at hand. Orchestration only: the fits and the measures are the
# functions of the package (cox, parsurv, cure, csc, fg, directcif, brier_score, auc_t,
# calibration, ph_test).

# ----------------------------------------------------------------------------------------------
# candidate models
# ----------------------------------------------------------------------------------------------
# one candidate: name, family (for the grouping of the likelihood comparison), likelihood type
# ("full", "partial", "pseudo"), fit = function(formula, data), risk = function(fit, newdata, times)
.scan_cand <- function(name, family, lik, fit, risk, kind) list(name = name, family = family, lik = lik, fit = fit, risk = risk, kind = kind)

.risk_surv <- function(fit, nd, times) .sx_ew("complement", as.matrix(predict(fit, nd, times = times, type = "survival")))

.scan_candidates <- function(type, cause, depth, ev, plateau, K, frailty = FALSE) {
  cand <- list()
  add <- function(x) cand[[length(cand) + 1L]] <<- x
  rich <- ev >= 50L                                   # enough events for the flexible models
  if (type == "single" && frailty) {
    # shared frailty: Cox and parametric models with frailty(id), and Cox, Weibull (and cure models)
    # with the clusters ignored for comparison; predictions are marginal (a new cluster)
    add(.scan_cand("Cox + frailty", "semi-parametric", "partial", function(f, d) cox(f, d), .risk_surv, "cox_frailty"))
    add(.scan_cand("Cox, clusters ignored", "semi-parametric", "partial", function(f, d) cox(.drop_frailty(f), d), .risk_surv, "cox"))
    par <- list(c("exponential", "PH"), c("weibull", "PH"), c("gompertz", "PH"), c("lognormal", "AFT"), c("loglogistic", "AFT"))
    if (depth != "quick" && rich) par <- c(par, list(c("rp", "PH")))
    for (p in par) local({
      b <- p[1L]; s <- p[2L]
      add(.scan_cand(paste0("parametric ", .par_label[[b]], " (", s, ") + frailty"), "parametric (full likelihood)", "full",
                     function(f, d) parsurv(f, d, baseline = b, scale = s), .risk_surv, "parsurv_frailty"))
    })
    add(.scan_cand("parametric Weibull (PH), clusters ignored", "parametric (full likelihood)", "full",
                   function(f, d) parsurv(.drop_frailty(f), d, baseline = "weibull", scale = "PH"), .risk_surv, "parsurv"))
    if (plateau)
      add(.scan_cand("cure mixture Weibull, clusters ignored", "parametric (full likelihood)", "full",
                     function(f, d) cure(.drop_frailty(f), d, baseline = "weibull", type = "mixture"), .risk_surv, "cure"))
    return(cand)
  }
  if (type == "single") {
    add(.scan_cand("Cox", "semi-parametric", "partial", function(f, d) cox(f, d), .risk_surv, "cox"))
    par <- list(c("exponential", "PH"), c("weibull", "PH"), c("gompertz", "PH"), c("lognormal", "AFT"), c("loglogistic", "AFT"))
    if (depth != "quick" && rich) par <- c(par, list(c("gengamma", "AFT"), c("rp", "PH")))
    if (depth == "full" && rich) par <- c(par, list(c("pwexp", "PH")))
    for (p in par) {
      local({
        b <- p[1L]; s <- p[2L]
        add(.scan_cand(paste0("parametric ", .par_label[[b]], " (", s, ")"), "parametric (full likelihood)", "full",
                       function(f, d) parsurv(f, d, baseline = b, scale = s), .risk_surv, "parsurv"))
      })
    }
    if (plateau) {
      cb <- if (depth == "quick") "weibull" else if (depth == "full" && rich) names(.par_dists) else c("weibull", "lognormal")
      for (b in cb) for (ty in if (depth == "full") c("mixture", "nonmixture") else "mixture") {
        local({
          bb <- b; tt <- ty
          add(.scan_cand(paste0("cure ", tt, " ", .par_label[[bb]]), "parametric (full likelihood)", "full",
                         function(f, d) cure(f, d, baseline = bb, type = tt), .risk_surv, "cure"))
        })
      }
    }
    return(cand)
  }
  rc <- function(fit, nd, times) as.matrix(predict(fit, nd, times = times, cause = cause))
  add(.scan_cand("cause-specific Cox", "semi-parametric", "partial", function(f, d) csc(f, d), rc, "csc"))
  add(.scan_cand("Fine-Gray", "semi-parametric", "pseudo", function(f, d) fg(f, d, cause = cause),
                 function(fit, nd, times) as.matrix(predict(fit, nd, times = times)), "fg"))
  all_forms <- depth == "full" && rich              # every distribution, link and estimator of the package
  hz <- if (depth == "quick") "weibull" else if (all_forms) names(.par_dists) else c("weibull", "lognormal", if (rich) "rp")
  for (b in hz) local({
    bb <- b
    add(.scan_cand(paste0("cause-specific ", .par_label[[bb]]), "parametric (full likelihood)", "full",
                   function(f, d) csc(f, d, baseline = bb), rc, "csc_par"))
  })
  dir <- list(c("gompertz", "PH", "joint"), c("gompertz", "PO", "joint"), c("gompertz", "PH", "weighted"), c("gompertz", "PO", "weighted"))
  if (depth != "quick") {
    dir <- c(dir, list(c("gompertz", "PH", "constrained")))
    if (rich) dir <- c(dir, list(c("gompertz", "GOR", "weighted"), c("mix_weibull", "PH", "weighted")))
  }
  dir <- lapply(dir, function(s) c(s, if (s[3L] == "constrained") "weibull" else "logistic"))
  if (all_forms) {
    base <- c("gompertz", "gompertz3", "weibull", "mix_weibull", "mix_loglogistic", "mix_lognormal", "logistic3", "spline")
    for (b in base) {
      for (l in c("PH", "PO", "GOR")) for (e in c("joint", "weighted")) dir <- c(dir, list(c(b, l, e, "logistic")))
      if (!b %in% c("weibull", "spline")) dir <- c(dir, list(c(b, "PH", "constrained", "weibull")))   # needs a plateau
    }
    for (g in c("logistic", "loglogistic", "lognormal")) dir <- c(dir, list(c("gompertz", "PH", "constrained", g)))
    dir <- unique(dir)
  }
  for (s in dir) local({
    b <- s[1L]; l <- s[2L]; e <- s[3L]; g <- s[4L]
    # the constrained model names its G where it is not the Weibull one
    nm <- paste0("direct ", b, " ", l, ", ", e, if (e == "constrained" && g != "weibull") paste0(" (G ", g, ")"))
    fam <- if (e == "weighted") "direct, weighted" else "parametric (full likelihood)"
    add(.scan_cand(nm, fam, if (e == "weighted") "pseudo" else "full",
                   function(f, d) directcif(f, d, baseline = b, link = l, estimation = e, cause = cause, cond = g),
                   rc, paste0("direct_", e)))
  })
  # the Fine-Gray models of all causes made coherent (their incidences cannot add up to more than one)
  if (depth == "full")
    add(.scan_cand("coherent Fine-Gray", "semi-parametric", "pseudo",
                   function(f, d) structure(list(fits = lapply(seq_len(K), function(k) fg(f, d, cause = k))), class = "sx_scan_coherent"),
                   function(fit, nd, times) {
                     e <- do.call(cif_coherent, c(fit$fits, list(newdata = nd, times = times, interval = FALSE)))@estimates
                     matrix(e$coherent[e$cause == cause], nrow = nrow(nd), byrow = TRUE)
                   }, "coherent"))
  # the constrained model with time ratios of the competing causes for all covariates
  if (depth != "quick" && rich)
    add(.scan_cand("direct gompertz PH, constrained, timing", "parametric (full likelihood)", "full",
                   function(f, d) directcif(f, d, baseline = "gompertz", link = "PH", estimation = "constrained", cause = cause,
                                            cond = "weibull", timing = stats::reformulate(attr(stats::terms(f), "term.labels"))),
                   rc, "direct_constrained"))
  cand
}

# the model families that families = can name, and the family of a candidate
.scan_families <- c("cox", "parsurv", "cure", "csc", "fg", "directcif", "cif_coherent", "rforest", "fg_path")
.scan_family_of <- function(kind) switch(kind, cox = , cox_frailty = "cox", parsurv = , parsurv_frailty = "parsurv", cure = "cure",
                                         csc = , csc_par = "csc", fg = "fg", coherent = "cif_coherent", direct_joint = , direct_weighted = , direct_constrained = "directcif", "")

# risk of a model given by the user. A fit of this package is read as compare_models() reads it (.cv_predict: the probability of the
# event or the cumulative incidence, never a linear predictor); another object by its predict() method
.scan_user_risk <- function(type, cause) function(fit, nd, times) {
  if (inherits(fit, "S7_object") || type != "single") return(as.matrix(.cv_predict(fit, nd, times, cause)))
  tryCatch(as.matrix(.cv_predict(fit, nd, times, 1L)), error = function(e) {
    r <- tryCatch(.sx_need_probability(.risk_surv(fit, nd, times)), error = function(e) NULL)       # a method predict(type = "survival")
    if (is.null(r) || !identical(dim(r), c(nrow(nd), length(times)))) stop(e)
    r
  })
}

# the candidates of families =: "auto" (by depth; "full" adds the forest and the penalised model), "none" (only models =), or names of
# families, which restrict the candidates of the depth to them
.scan_select <- function(families, type, cause, depth, ev, plateau, K, frail, seed) {
  if (!is.character(families) || !length(families) || anyNA(families))
    stop("families must be \"auto\", \"none\" or any of ", paste0("\"", .scan_families, "\"", collapse = ", "), call. = FALSE)
  if (identical(families, "none")) return(list())
  auto <- identical(families, "auto")
  if (!auto) {
    bad <- setdiff(families, .scan_families)
    if (length(bad)) stop("families: \"", bad[1L], "\" is not a model family; give \"auto\", \"none\" or any of ",
                          paste0("\"", .scan_families, "\"", collapse = ", "), call. = FALSE)
    ok <- if (frail) c("cox", "parsurv", "cure") else if (type == "single") c("cox", "parsurv", "cure", "rforest", "fg_path")
          else c("csc", "fg", "directcif", "cif_coherent", "rforest", "fg_path")
    bad <- setdiff(families, ok)
    if (length(bad)) stop("families: \"", bad[1L], "\" does not apply to ", if (frail) "a formula with frailty()" else if (type == "single") "one event type" else "competing risks",
                          "; the families for these data are ", paste0("\"", ok, "\"", collapse = ", "), call. = FALSE)
  }
  # a family named by itself is complete also below depth = "full" where it has one model only
  cand <- .scan_candidates(type, cause, if ("cif_coherent" %in% families) "full" else depth, ev, plateau || "cure" %in% families, K, frailty = frail)
  if ("cif_coherent" %in% families && depth != "full")
    cand <- c(Filter(function(cd) cd$kind != "coherent", .scan_candidates(type, cause, depth, ev, plateau || "cure" %in% families, K, frailty = frail)),
              Filter(function(cd) cd$kind == "coherent", cand))
  if (!auto) cand <- Filter(function(cd) .scan_family_of(cd$kind) %in% families, cand)
  extra <- if (!auto) intersect(c("rforest", "fg_path"), families) else if (depth == "full" && !frail) c("rforest", "fg_path")
  rng <- if (.seed_core(seed)) "core" else "R"
  for (m in extra) {
    arg <- if (m == "rforest") "splitmethod" else "penalty"
    for (v in if (depth == "full") eval(formals(get(m, mode = "function"))[[arg]]) else list(NULL)) local({
      a <- c(list(m, seed = as.integer(seed), rng = rng), if (!is.null(v)) stats::setNames(list(v), arg))
      spec <- do.call(sx_model, a)
      nm <- if (m == "rforest" && !is.null(v)) paste0("random forest (", v, " splits)") else attr(spec, "sx_name")
      cand[[length(cand) + 1L]] <<- .scan_cand(nm, if (m == "rforest") "random forest" else "penalised",
                                               if (m == "rforest") "none" else "pseudo", function(f, d) spec(f, d, cause = cause),
                                               .scan_user_risk(type, cause), "user")
    })
  }
  cand
}

# ----------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------
.scan_converged <- function(fit) {
  if (inherits(fit, "sx_scan_coherent")) return(all(vapply(fit$fits, .scan_converged, logical(1))))
  if (S7::S7_inherits(fit, CSCFit) || S7::S7_inherits(fit, ParCSCFit))
    return(all(vapply(fit@models, function(m) isTRUE(if (is.list(m)) m$converged %||% TRUE else m@converged), logical(1))))
  v <- tryCatch(fit@converged, error = function(e) TRUE)
  if (S7::S7_inherits(fit, SurvXFGPath)) v <- v[.penfg_index(fit, NULL, all_ok = FALSE)]     # at the chosen lambda
  isTRUE(v)
}

.scan_loglik <- function(fit) {
  if (S7::S7_inherits(fit, DirectCIFFit)) return(c(fit@loglik, length(fit@coefficients)))
  ll <- tryCatch(logLik(fit), error = function(e) NULL)
  if (is.null(ll)) return(c(NA_real_, NA_real_))
  c(as.numeric(ll), attr(ll, "df"))
}

# trapezoidal integral of y(t) on the grid (with y(0) = 0), divided by the last grid point
.scan_integrate <- function(grid, y) {
  r <- .C(SX_integrate_grid, length(grid), as.double(grid), as.double(y), out = double(1), rc = integer(1), NAOK = TRUE,
          PACKAGE = "SurvX")
  .sx_rc(r$rc, "integrated Brier score")
  if (is.nan(r$out)) NA_real_ else r$out
}

.scan_brier_curve <- function(time, status, risk, grid, cause) {
  unname(.sx_measures(time, status, risk, grid, cause)[, 1:2, drop = FALSE])
}

# time-averaged value of a curve on the grid: trapezoidal integral over the grid points where it is
# defined, divided by their range (integrated AUC; Heagerty & Zheng 2005, with uniform weights)
.scan_mean_curve <- function(grid, y) {
  r <- .C(SX_mean_curve, length(grid), as.double(grid), as.double(y), out = double(1), rc = integer(1), NAOK = TRUE,
          PACKAGE = "SurvX")
  .sx_rc(r$rc, "time-averaged AUC")
  if (is.nan(r$out)) NA_real_ else r$out
}

# the non-parametric estimate of the event probability of the cause at the times (no covariates)
.scan_np <- function(time, status, cause, at) {
  r <- .C(SX_np_curve, length(time), as.double(time), as.integer(status), as.integer(cause), length(at), as.double(at),
          out = double(length(at)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "non-parametric estimate")
  r$out
}

# a plateau in the Kaplan-Meier curve: a screening rule, not a test. The curve is flat over the
# last fifth of follow-up or more, with at least 10% of the subjects event-free at its end.
.scan_plateau <- function(time, status) {
  ev <- time[status > 0L]
  if (!length(ev)) return(FALSE)
  d <- data.frame(time = time, status = as.integer(status > 0L))
  cv <- km(Event(time, status) ~ 1, d)@curves[[1L]]
  s_end <- utils::tail(cv$surv, 1L)
  .sx_cmp("ge", .sx_ew("sub", max(time), max(ev)), .sx_ew("mul", 0.2, max(time))) && .sx_cmp("ge", s_end, 0.1) &&
    sum(.sx_cmp("gt", time, max(ev))) >= 10L
}

# the formula without its frailty() term (the model with the clusters ignored)
.drop_frailty <- function(formula) {
  tt <- stats::terms(formula, specials = "frailty")
  i <- attr(tt, "specials")$frailty
  if (is.null(i)) return(formula)
  lab <- attr(tt, "term.labels")
  drop <- which(attr(tt, "factors")[i, ] > 0)
  # stats::terms() keeps offset() out of the term labels: it stays in the model (project rule 7)
  keep <- c(lab[-drop], vapply(as.list(attr(tt, "variables"))[-1L][attr(tt, "offset")], function(v) paste(deparse(v), collapse = " "), ""))
  fo <- stats::reformulate(if (length(keep)) keep else "1", response = formula[[2L]])
  environment(fo) <- environment(formula)
  fo
}

# folds of whole clusters (frailty models: the subjects of a cluster are never split between the
# fitted and the predicted part)
.scan_folds_cluster <- function(cluster, folds, seed) {
  g <- as.integer(as.factor(cluster))
  C <- max(g)
  if (C < folds) stop("fewer clusters (", C, ") than folds (", folds, ")", call. = FALSE)
  fc <- .sx_folds(rep(0L, C), folds, seed)
  fc[g]
}

.scan_folds <- function(status, folds, seed) .sx_folds(status, folds, seed)

.scan_checks <- function(fit, cand, n, covariates = TRUE) {
  msg <- character(0)
  if (!.scan_converged(fit)) msg <- c(msg, "did not converge")
  # constant effects over time: tested where ph_test() has a test (Cox and Fine-Gray models), otherwise said to be untested; a forest and
  # the models of the risk at chosen times do not assume them
  parts <- if (inherits(fit, "sx_scan_coherent")) fit$fits else list(fit)
  of <- function(cl) all(vapply(parts, S7::S7_inherits, NA, class = cl))
  if (!inherits(parts[[1L]], "S7_object")) msg <- c(msg, "assumptions not checked")
  else if (covariates && !of(SurvXForest) && !.sx_fixed_time(fit)) {
    p <- if ((of(CoxFit) || of(CSCFit) || of(FineGrayFit)) && !of(FrailtyFit))
      unlist(lapply(parts, function(m) tryCatch({ t <- suppressWarnings(ph_test(m))@table; t$p[t$term == "GLOBAL"] }, error = function(e) NA_real_)))
    if (any(p < 0.05, na.rm = TRUE)) msg <- c(msg, paste0("PH doubtful (global p ", sub("^(= )<", "< ", paste0("= ", .pval(min(p, na.rm = TRUE)))), ")"))
    if (!length(p) || anyNA(p)) msg <- c(msg, "constant effects not tested")
  }
  if (cand$kind %in% c("cox_frailty", "parsurv_frailty") && isTRUE(tryCatch(fit@boundary, error = function(e) FALSE)))
    msg <- c(msg, "frailty variance estimated at 0 (no clustering effect)")
  if (cand$kind == "direct_joint") {
    d <- fit@diagnostics
    if (isTRUE(d$n_exceed_range > 0)) msg <- c(msg, sprintf("sum of CIFs > 1 for %s%% within follow-up", .num(.sx_ew("mul", 100, .sx_ew("div", d$n_exceed_range, n)), 0L)))
  }
  if (!length(msg)) "ok" else paste(msg, collapse = "; ")
}

# ----------------------------------------------------------------------------------------------
# model_scan
# ----------------------------------------------------------------------------------------------
#' Fit and compare all suitable models for a data set
#'
#' @description
#' Fits every model of the package that suits the data (one event type or competing risks) and
#' compares them on criteria that are valid for the comparison at hand: cross-validated prediction
#' for all models, the likelihood only within the models that share one, and checks of the
#' assumptions of every model. The result is a ranking with the models that predict equally well
#' grouped together, a reading in plain words, figures and, with \code{report()}, a complete HTML
#' report with the methods and references.
#'
#' \strong{Use it when} you want an overview of how the models of the package fit your data before
#' choosing one, or want to show that the conclusion does not depend on the model.
#'
#' \strong{Use something else when} the models and times are already chosen (\code{\link{compare_models}}), given predictions
#' are evaluated without refitting (\code{\link{assess}}), help is wanted in choosing which model suits the question
#' (\code{\link{model_guide}}), or the data have delayed entry.
#'
#' \strong{It does not choose for you.} Models whose prediction error differs by less than its
#' standard error are equally good for prediction; choose among them on the question (rates or
#' risks), the assumptions and simplicity. Confidence intervals of a model chosen from the table
#' do not account for the choice.
#' @param formula \code{Event(time, status) ~ covariates}, with at least one covariate or an \code{offset()}. Status
#'   0/1 for one event type; 0, 1, ..., K for competing risks. Delayed entry is not supported.
#'   With one event type the formula may contain \code{+ frailty(id)}: the candidates are then Cox
#'   and parametric models with a shared gamma frailty (\code{\link{frailty}}) and, for comparison,
#'   Cox and Weibull models (and a cure model) with the clusters ignored; the folds keep every
#'   cluster whole and the predictions are for a subject from a new cluster (frailty integrated out).
#' @param data a data frame. Rows with missing values in the variables of \code{formula} are
#'   removed.
#' @param cause competing risks: the cause whose cumulative incidence is predicted and compared.
#' @param goal \code{"prediction"} (default): the ranking is the answer. \code{"effect"}: in
#'   addition, \code{summary()} and the report show the effect of every covariate in every model,
#'   side by side, on the scale of each model (hazard ratio, subdistribution hazard ratio, odds
#'   ratio, time ratio).
#' @param times times for the AUC and the calibration error. Default: the quartiles of the event
#'   times of the cause.
#' @param horizon upper limit of the integrated Brier score, one time not before the first event. Default: the smaller of the 90th
#'   percentiles of the event times of the cause and of all observed times.
#' @param folds number of cross-validation folds (at least 2).
#' @param seed seed of the fold assignment: a whole number, or \code{NULL} (default) to take the
#'   seed from the random numbers of the session (so that \code{set.seed()} before the call governs
#'   the result). With \code{rng = "R"} and a number the state of the session's generator is left as
#'   it was; with \code{rng = "core"} a whole number is required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @param depth how many models: \code{"quick"} (the basic models), \code{"standard"} (default), or
#'   \code{"full"} (every form of model that can be ranked, see Details; many more models and a longer run). Flexible models
#'   (generalized gamma, splines, GOR link) are tried only with at least 50 events of the cause.
#' @param models optional list of additional models, each \code{\link{sx_model}()} (which names itself) or a named function
#'   \code{function(formula, data)} returning a fit with a \code{predict(fit, newdata, times, ...)}
#'   method (the probability of the event or cumulative incidence of the cause, or for one event
#'   type \code{type = "survival"}). They are added to the candidates of \code{families}. A model of the risk at chosen times
#'   (\code{cifreg_binom()}, \code{pseudo_glm()}) must be fitted at the \code{times} of the scan, as \code{sx_model("cifreg_binom",
#'   exposure = )} is; it is scored at these times only and gets no integrated score and no rank.
#' @param families which models of the package are candidates. \code{"auto"} (default): those that suit the data, by
#'   \code{depth}. Or one or several of \code{"cox"}, \code{"parsurv"}, \code{"cure"} (one event type), \code{"csc"},
#'   \code{"fg"}, \code{"directcif"}, \code{"cif_coherent"} (competing risks), \code{"rforest"}, \code{"fg_path"} (both): the candidates of these
#'   families only, at the variants of \code{depth}; \code{"cure"} named here is fitted also without a plateau. \code{"none"}:
#'   only \code{models}. A family that does not suit the data is refused with the list of those that do.
#' @param measures the measures reported besides the integrated Brier score that ranks the models, as in
#'   \code{\link{compare_models}}: \code{"auto"} (Brier score with IPA, AUC, calibration), or one or several of \code{"brier"},
#'   \code{"ibs"}, \code{"auc"}, \code{"calibration"}, \code{"d"} (Royston-Sauerbrei \eqn{D} and \eqn{R^2_D}; one event type, no
#'   clusters) and \code{"threshold"} (with \code{cutoffs}). The ranking is always by the integrated Brier score, a proper score
#'   over the whole time range, so that the criterion cannot be chosen after the results are seen.
#' @param cutoffs,se as in \code{\link{compare_models}}: the risk cutoffs of \code{measures = "threshold"}, and whether the
#'   standard errors at \code{times} include the estimation of the censoring distribution (\code{"estimated"}, default) or not
#'   (\code{"conservative"}).
#' @param verbose print the name of every model while it is fitted.
#' @param x a result of \code{model_scan()} (\code{report()} also takes results of \code{\link{assess}}, \code{\link{compare_models}},
#'   \code{\link{model_guide}}, \code{\link{time_effects}}, \code{\link{adjusted_risk}},
#'   \code{\link{separable_effects}} and \code{\link{sim_surv}}; for the last see \code{\link{sim_describe}}).
#' @param file (\code{report()}) the HTML file to write, for example \code{"report.html"}; an existing file of this name is replaced.
#'   \code{NULL} (default): the report is written to a temporary file, which an interactive session shows at once in the viewer or the browser
#'   and which is deleted when R ends. Nothing is ever written to the working directory unless it is named here.
#' @param ... \code{report()}: \code{width} and \code{height} of the figures in inches, at most 200 (default 7 x 5; 8 x 4.5 for \code{\link{compare_models}} and
#'   \code{\link{adjusted_risk}}, 9 x 4.5 for \code{\link{separable_effects}}).
#' @details
#' \subsection{The models}{
#' \describe{
#'   \item{One event type}{\code{\link{cox}}; \code{\link{parsurv}} with the exponential, Weibull,
#'     Gompertz (PH), log-normal and log-logistic (AFT) distributions, with \code{depth = "standard"}
#'     also the generalized gamma and the Royston-Parmar spline, with \code{"full"} the piecewise
#'     exponential; \code{\link{cure}} models (mixture) when the Kaplan-Meier curve levels off, with the Weibull and
#'     log-normal distributions (\code{"quick"}: Weibull). The screening rule for a plateau: the curve is flat over at
#'     least the last fifth of follow-up, with at least 10\% of the subjects event-free and at least
#'     10 subjects censored after the last event. It is not a test; look at \code{plot(km(...))}.}
#'   \item{Competing risks}{cause-specific Cox and parametric (Weibull, log-normal, spline) models
#'     (\code{\link{csc}}); \code{\link{fg}}; direct models (\code{\link{directcif}}): joint and weighted Gompertz
#'     with PH and PO links, the constrained model with a Gompertz baseline, and with \code{"standard"} the weighted
#'     GOR link and Weibull mixture and the time ratios of the competing causes (\code{timing}).}
#'   \item{\code{depth = "full"}}{every form of model of the package that can be ranked: \code{cure} models, mixture and
#'     non-mixture, with every distribution of \code{\link{parsurv}}; cause-specific models with every one of these
#'     distributions; direct models with every baseline, the PH, PO and GOR links, joint and weighted, the constrained
#'     model with every baseline that has a plateau (PH link, Weibull \eqn{G}) and with every \eqn{G} (Gompertz); the Fine-Gray models of all
#'     causes made coherent (\code{\link{cif_coherent}}); \code{\link{rforest}} with every split method; \code{\link{fg_path}}
#'     with every penalty. The exponential and Weibull distributions on the AFT scale are not repeated, being the same
#'     models as on the PH scale. Numerical settings (number of trees, degrees of freedom, cut points, \eqn{\alpha} of the
#'     elastic net) stay at their defaults; other values are given in \code{models}. Models that do not converge or cannot
#'     be fitted are listed as not fitted. With fewer than 50 events of the cause the distributions, links and baselines
#'     beyond those of \code{"standard"} are not tried.}
#' }
#' }
#' \subsection{The criteria}{
#' Three kinds of evidence are kept apart:
#' \enumerate{
#'   \item \strong{Prediction, for every model.} Every model is fitted in K-fold cross-validation and
#'     predicts the probability of the event (or cumulative incidence of the cause) of the left-out
#'     subjects. On the pooled out-of-fold predictions: the integrated Brier score (IBS) over
#'     \code{(0, horizon]} with inverse probability of censoring weights, the index of prediction
#'     accuracy (IPA, 1 minus the ratio to the model without covariates), the time-dependent AUC and
#'     the calibration error at \code{times}. These measures compare any models, whatever their
#'     likelihood.
#'   \item \strong{Likelihood, within comparable models only.} AIC is reported for the models with a
#'     full likelihood of the same data: the parametric and cure models for one event type; the
#'     parametric cause-specific, joint and constrained direct models for competing risks (their
#'     likelihoods are all the joint density of the time and the cause). The Cox and cause-specific
#'     Cox models have a partial likelihood, Fine-Gray and weighted direct models a weighted
#'     pseudo-likelihood: no AIC.
#'   \item \strong{Checks.} Convergence; the test of proportional hazards (\code{\link{ph_test}}) for the
#'     Cox and cause-specific Cox models and of proportional subdistribution hazards for the Fine-Gray models. The other models with
#'     covariate effects that are constant over time (parametric, cure, frailty, direct and penalised models) have no such test here, and the table says so.
#'     For joint direct models, subjects whose predicted incidences add up to more than
#'     one; and for every model the largest distance between its average predicted risk and the
#'     non-parametric estimate (Kaplan-Meier or Aalen-Johansen) on the evaluation grid.
#' }
#' }
#' \subsection{Ranking}{
#' The models are ranked on the cross-validated IBS. The standard error of the difference from the
#' best model is the standard deviation of the fold-wise differences in IBS divided by the square
#' root of the number of folds (a paired comparison: the same folds for every model). Every model
#' within one standard error of the best gets rank 1: the one-standard-error rule of Hastie,
#' Tibshirani and Friedman (2009, Section 7.10). The other models are numbered after them in the
#' order of their IBS (\code{as.data.frame(x)}, columns \code{rank} and \code{equivalent}). The printed table is
#' in the order of the IBS and marks the models of rank 1 in the column \code{near best}. The reading also says when no model predicts clearly better than the model
#' without covariates (largest IPA below 0.01), and when AIC clearly disfavours (dAIC > 10) a model
#' of rank 1.
#' }
#' @section Interpreting the result:
#' \describe{
#'   \item{\code{IBS}, \code{from best (SE)}, \code{near best}}{prediction error, lower is better; its difference from the
#'     best model with the standard error of that difference; and \code{yes} where the difference is at most one standard
#'     error. Such a difference is not evidence that one model predicts better; with a large standard error it is not
#'     evidence of equality either.}
#'   \item{\code{IPA \%}}{share of the prediction error of the model without covariates that the model
#'     removes, in percent; 0 = no better than no covariates, negative = worse.}
#'   \item{\code{AUC}}{discrimination at \code{times} (averaged): the probability that a subject who
#'     has the event by \eqn{t} has a higher predicted risk than one who does not.}
#'   \item{\code{calib}}{calibration error at \code{times} (averaged): mean absolute difference
#'     between predicted and observed risk in ten risk groups. Small is good.}
#'   \item{\code{dAIC}}{difference from the smallest AIC among the comparable models. Differences
#'     below 2 are small, above 10 large (Burnham and Anderson 2002, Section 2.6).}
#'   \item{\code{checks}}{"ok" (every check that applies was made and found nothing), or the problems found. A model with a problem can still predict well;
#'     it should not be used to interpret effects without addressing the problem. "PH doubtful": the global test of proportional
#'     (subdistribution) hazards has p < 0.05. "constant effects not tested": an assumption that was not examined, neither a
#'     problem nor a confirmation. "assumptions not checked": a model of another package.}
#'   \item{Rates or risks}{with competing risks, the cause-specific models describe the rate of the
#'     event among those still event-free; Fine-Gray and the direct models describe the cumulative
#'     incidence. They answer different questions, and a covariate can have different effects on
#'     the two (Putter, Fiocco and Geskus 2007; Latouche et al. 2013). \code{goal = "effect"} shows
#'     both side by side.}
#' }
#' A sentence for a report: \emph{"We compared twelve candidate models in 5-fold cross-validation.
#' Four models, the cause-specific Cox model, the Fine-Gray model and two direct parametric models,
#' had integrated Brier scores within one standard error of the best (0.112); we report the
#' Fine-Gray model, whose subdistribution hazard ratios refer to the cumulative incidence."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring}{as for every measure that uses censoring weights; the Kaplan-Meier
#'     estimate of the censoring distribution has no covariates.}
#'   \item{Enough events}{with fewer than about 10 events per fold and cause, the fold-wise measures
#'     are unstable and many flexible models fail; use \code{folds = 3} or \code{depth = "quick"}.}
#'   \item{The candidate set}{the ranking only compares the models that were fitted. Models that
#'     failed are listed under "Not fitted".}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{Not fitted: ...}}{the model failed on the full data or did not give finite
#'     predictions; with \code{verbose = TRUE} the models are named as they are fitted.}
#'   \item{\code{IBS} is \code{-}}{the model failed in at least one fold (\code{folds_failed} in
#'     \code{as.data.frame(x)}).}
#'   \item{\code{no model could be compared. ...}}{every candidate was left out; the message gives the reason for each.}
#'   \item{\code{families: "..." does not apply to ...}}{for example \code{"fg"} with one event type.}
#'   \item{\code{predict() of this model gives values outside [0, 1] ...}}{a model of \code{models} returns something else than
#'     a probability, for example a linear predictor; it is listed as not fitted.}
#'   \item{\code{UNRELIABLE VALUES at time ...}, \code{horizon = ... is beyond ...}}{a time after the last observed time cannot be evaluated;
#'     the reading then says NOT RELIABLE in place of naming a best model. Give times within the follow-up.}
#'   \item{\code{fewer clusters than folds}, \code{fewer subjects than folds}}{give fewer \code{folds}.}
#'   \item{Long computing times}{every model is fitted \code{folds + 1} times; the weighted GOR and
#'     spline models are the slowest. Use \code{depth = "quick"} first.}
#' }
#' @section Works with:
#' The additional \code{models} come from \code{\link{sx_model}} or a function. Not candidates: \code{\link{landmark}} models
#' (they predict from a landmark time), \code{\link{cifreg_binom}} and \code{\link{pseudo_glm}} (chosen times only; give them in \code{models}),
#' curves by group (\code{\link{km}}, \code{\link{aj}}) and models of treatment effects (\code{\link{causal_forest}}). The result has \code{print()},
#' \code{summary()}, \code{plot()}, \code{ggplot2::autoplot()} (one figure per call, chosen by \code{which}),
#' \code{as.data.frame()}, \code{report()} and \code{\link{sx_references}}. It is a comparison, not a model: \code{coef()} and
#' \code{predict()} are not defined, and \code{\link{assess}} and \code{\link{compare_models}} refuse it; take the fitted
#' models from the slot \code{fits} (for example \code{x@fits[["Cox"]]}).
#' @section Validation:
#' \code{model_scan()} calls the functions of the package, which are validated against reference
#' implementations (see their help pages and \code{vignette("validation", package = "SurvX")}),
#' and the measures of \code{\link{brier_score}}, \code{\link{auc_t}} and \code{\link{calibration}}.
#' The fold assignment, ranking and standard errors are tested in the test suite of the package.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{ModelScan}. \code{x@table} (also \code{as.data.frame(x)}) has one
#' row per model: \code{model}, \code{family}, \code{likelihood} (\code{"full"}, \code{"partial"},
#' \code{"pseudo"}), \code{fitted}, \code{converged}, \code{loglik}, \code{npar}, \code{aic},
#' \code{delta_aic}, \code{ibs_cv}, \code{ipa_cv}, \code{auc_cv} (mean over \code{times}), \code{iauc_cv}
#' (time-averaged AUC over the grid: trapezoidal integral over the grid points where the AUC is
#' defined, divided by their range), \code{calib_cv}, \code{ici_cv} (mean ICI over \code{times}),
#' \code{np_distance}, \code{folds_failed}, \code{checks}, \code{rank}, \code{diff_best},
#' \code{se_diff}, \code{equivalent}. Also \code{x@per_time} (measures at each of \code{times},
#' with the standard errors, paired differences, O/E and ICI of \code{\link{compare_models}}, cross-validated; with
#' \code{measures = "d"} also \code{d_cv}, \code{r2_d_cv} and their limits), \code{x@threshold} (\code{measures = "threshold"}),
#' \code{x@measures},
#' \code{x@brier} (cross-validated Brier score on the grid), \code{x@effects} (with
#' \code{goal = "effect"}) and \code{x@fits} (the models fitted to the full data, for further use).
#' \code{x@seed} and \code{x@rng} record the seed and the generator (\code{"R"} or \code{"core"}).
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(x)} \tab the ten best models, the reading, the models not fitted with the reason, and the meaning of the columns; with \code{goal = "effect"} the effects of the covariates \cr
#'   \code{summary(x)} \tab the same for all models, with the threshold table when it was asked for \cr
#'   \code{plot(x, which)} \tab \code{"ranking"} (IBS with the standard error of the difference from the best model; filled circles: the models
#'     of rank 1, open circles: the others), \code{"fit"} (average prediction
#'     against the non-parametric estimate), \code{"brier"} (prediction error over time),
#'     \code{"calibration"}; \code{top} models in the last three; \code{legend}, \code{reference} (dotted and diagonal reference
#'     lines) and \code{interval} (the standard-error bars) switch layers off; \code{col}, \code{lwd}; \code{title}, \code{subtitle},
#'     \code{xlab}, \code{ylab}, \code{caption} are the package text when not given, a string to replace it, \code{NULL} to remove it \cr
#'   \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file}: tables, figures, methods, references (for \code{\link{assess}},
#'     \code{\link{compare_models}} and \code{\link{model_guide}} also the settings and the call) \cr
#'   \code{as.data.frame(x, what)} \tab \code{"table"} (default), \code{"per_time"} or \code{"threshold"} \cr
#'   \code{\link{sx_references}(x)} \tab the references of the methods \cr
#' }
#' @references
#' \emph{Prediction error and its estimation under censoring}
#'
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic
#' classification schemes for survival data. Stat Med 18:2529-2545.
#'
#' Gerds TA, Schumacher M (2006) Consistent estimation of the expected Brier score in general
#' survival models with right-censored event times. Biom J 48:1029-1040.
#'
#' Kattan MW, Gerds TA (2018) The index of prediction accuracy: an intuitive measure useful for
#' evaluating risk prediction models. Diagn Progn Res 2:7.
#'
#' \emph{Discrimination and calibration}
#'
#' Blanche P, Dartigues JF, Jacqmin-Gadda H (2013) Estimating and comparing time-dependent areas
#' under receiver operating characteristic curves for censored event times with competing risks.
#' Stat Med 32:5381-5397.
#'
#' Gerds TA, Andersen PK, Kattan MW (2014) Calibration plots for risk prediction models in the
#' presence of competing risks. Stat Med 33:3191-3203.
#'
#' \emph{Cross-validation and model choice}
#'
#' Hastie T, Tibshirani R, Friedman J (2009) The Elements of Statistical Learning, 2nd ed.
#' Springer, Section 7.10.
#'
#' Akaike H (1974) A new look at the statistical model identification. IEEE Trans Automat Contr
#' 19:716-723.
#'
#' Burnham KP, Anderson DR (2002) Model Selection and Multimodel Inference: A Practical
#' Information-Theoretic Approach, 2nd ed. Springer.
#'
#' \emph{Rates and risks with competing risks}
#'
#' Putter H, Fiocco M, Geskus RB (2007) Tutorial in biostatistics: competing risks and multi-state
#' models. Stat Med 26:2389-2430.
#'
#' Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013) A competing risks analysis should
#' report results on all cause-specific hazards and cumulative incidence functions. J Clin
#' Epidemiol 66:648-653.
#'
#' All references: \code{sx_references("model_scan")}.
#' @seealso
#' \code{\link{compare_models}} (a chosen set of models at chosen times),
#' \code{\link{brier_score}}, \code{\link{ph_test}}, \code{\link{time_effects}}, \code{\link{km}},
#' \code{\link{aj}}, \code{vignette("prediction", "SurvX")}.
#' @examples
#' ## one event type
#' set.seed(1)
#' n <- 300
#' d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n))
#' t <- rweibull(n, 1.4, exp(1 - 0.5 * d$x + 0.3 * d$z)); cens <- runif(n, 0, 5)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#' sc <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3)
#' sc
#' plot(sc, which = "ranking")
#'
#' \donttest{
#' ## competing risks, with the effects of the covariates in every model
#' set.seed(2)
#' n <- 400
#' g <- factor(sample(c("A", "B", "C"), n, TRUE))
#' t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8)
#' d2 <- data.frame(g, time = pmin(t1, t2, cens))
#' d2$status <- ifelse(d2$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' sc2 <- model_scan(Event(time, status) ~ g, d2, cause = 1,
#'                   goal = "effect", depth = "quick", folds = 3)
#' summary(sc2)
#' plot(sc2)
#' report(sc2, file = tempfile(fileext = ".html"))
#' }
#' @aliases ModelScan
#' @export
model_scan <- function(formula, data, cause = 1L, goal = c("prediction", "effect"), times = NULL, horizon = NULL,
                       folds = 5L, seed = NULL, rng = c("R", "core"), depth = c("standard", "quick", "full"), models = NULL, verbose = FALSE,
                       families = "auto", measures = "auto", cutoffs = NULL, se = c("estimated", "conservative")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  se <- match.arg(se)
  measures <- .sx_check_measures(measures, c("brier", "ibs", "auc", "calibration", "d", "threshold"), "model_scan()")
  if (identical(measures, "auto")) measures <- c("brier", "ibs", "auc", "calibration")
  if ("threshold" %in% measures && is.null(cutoffs)) stop("model_scan(): measures = \"threshold\" needs cutoffs =, the predicted-risk values at which to read sensitivity, specificity, PPV and NPV (for example cutoffs = c(0.1, 0.2))", call. = FALSE)
  if (!is.null(cutoffs) && !"threshold" %in% measures) stop("model_scan(): cutoffs = is used only with measures = \"threshold\"", call. = FALSE)
  if (!is.null(cutoffs) && (!is.numeric(cutoffs) || !length(cutoffs) || anyNA(cutoffs) || any(cutoffs < 0 | cutoffs > 1))) stop("model_scan(): cutoffs must be numbers between 0 and 1", call. = FALSE)
  seed <- .resolve_seed(seed, rng)
  cl <- match.call()
  goal <- match.arg(goal); depth <- match.arg(depth)
  cause <- .sx_compare_cause(cause); folds <- as.integer(folds)
  .sx_need_formula(formula, "model_scan()")
  if (missing(data) || is.null(data)) stop("data must be given", call. = FALSE)
  if (!is.null(times) && any(!is.finite(times) | times <= 0)) stop("times must be positive, finite numbers", call. = FALSE)
  if (!is.null(horizon) && length(horizon) != 1L) stop("horizon must be one positive time", call. = FALSE)
  u <- .sx_compare_data(formula, data); formula <- u$formula; data <- u$data
  f <- .sx_frame(formula, data, what = "model_scan()", frailty_ok = TRUE, specials_ok = TRUE, offset_ok = TRUE)
  frail <- !is.null(f$frailty)
  n <- length(f$time); p <- ncol(f$X); K <- max(f$status)
  .sx_compare_aligned(n, data)
  if (p < 1L && is.null(f$offset)) stop("model_scan() needs at least one covariate or an offset()", call. = FALSE)
  if (K < 1L) stop("no events", call. = FALSE)
  if (K == 1L && cause != 1L) stop("with one event type, cause must be 1", call. = FALSE)
  if (cause > K || !any(f$status == cause)) stop("no events of cause ", cause, call. = FALSE)
  if (folds < 2L) stop("folds must be at least 2", call. = FALSE)
  type <- if (K == 1L) "single" else "competing"
  if (frail && type != "single")
    stop("frailty() in model_scan() is for one event type (Cox and parametric models with a shared frailty); ",
         "for competing risks remove frailty()", call. = FALSE)
  ev <- sum(f$status == cause)
  tc <- f$time[f$status == cause]
  if (is.null(times)) times <- .sx_signif(.sx_quantile(tc, c(0.25, 0.5, 0.75)), 3L)
  times <- sort(unique(as.double(times)))
  if (is.null(horizon)) horizon <- min(.sx_quantile(tc, 0.9), .sx_quantile(f$time, 0.9))
  else {
    if (horizon < min(tc)) stop("horizon: nobody has the event by time ", format(horizon), "; the first event is at ", format(min(tc)), call. = FALSE)
    if (horizon > max(f$time))
      warning("model_scan(): horizon = ", format(horizon), " is beyond the last observed time (", format(max(f$time)), "): the Brier score cannot be ",
              "estimated there, and the ranking rests partly on such values; give a horizon up to that time", call. = FALSE)
  }
  .sx_compare_late(times, f$time, "model_scan()")
  grid <- .sx_seq(.sx_ew("div", horizon, 10), horizon, 10L)
  at <- sort(unique(c(grid, times)))
  ig <- match(grid, at); it <- match(times, at)
  plateau <- type == "single" && .scan_plateau(f$time, f$status)
  group <- f$frailty %||% f$cluster
  if ("d" %in% measures && (type != "single" || !is.null(group)))
    stop("model_scan(): measures = \"d\": D and R2_D are defined for one type of event without clusters or frailty terms (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1)", call. = FALSE)

  cand <- .scan_select(families, type, cause, depth, ev, plateau, K, frail, seed)
  if (!is.null(models)) {
    models <- .sx_compare_models_arg(models)
    for (nm in names(models)) local({
      spec <- models[[nm]]
      fun <- if (inherits(spec, "sx_model")) function(formula, data) spec(formula, data, cause = cause, times = times) else spec
      cand[[length(cand) + 1L]] <<- .scan_cand(nm, "user", "unknown", fun, .scan_user_risk(type, cause), "user")
    })
  }
  M <- length(cand)
  if (!M) stop("model_scan(): no candidate model: families = \"none\" needs models =", call. = FALSE)
  nms <- vapply(cand, `[[`, "", "name")
  .sx_compare_unique(nms)
  fold <- .sx_cv_folds(f$status, f$frailty %||% f$cluster, folds, seed)    # the folds of compare_models()
  fits <- vector("list", M); names(fits) <- vapply(cand, `[[`, "", "name")
  rows <- list(); bcurve <- list(); foldibs <- matrix(NA_real_, M, folds)
  pooled_t <- vector("list", M); iauc <- rep(NA_real_, M)
  np_grid <- .scan_np(f$time, f$status, cause, at)
  res <- .sx_crossfit(formula, data, lapply(cand, function(cd) {
    force(cd)
    list(name = cd$name, fit = function(formula, data) suppressWarnings(cd$fit(formula, data)), risk = function(fit, nd) {
      if (!.sx_fixed_time(fit)) return(cd$risk(fit, nd, at))
      M <- matrix(NA_real_, nrow(nd), length(at))          # a model of chosen times has no risk on the grid of the integrated score
      M[, it] <- cd$risk(fit, nd, times)
      M
    })
  }), length(at), folds, fold, verbose, fixed = it)
  has_x <- ncol(f$X) > 0L
  for (m in seq_len(M)) {
    cd <- cand[[m]]
    if (!res[[m]]$fitted) {
      rows[[m]] <- data.frame(model = cd$name, family = cd$family, likelihood = cd$lik, fitted = FALSE, converged = NA,
                              loglik = NA_real_, npar = NA_real_, ibs_cv = NA_real_, ipa_cv = NA_real_, auc_cv = NA_real_,
                              calib_cv = NA_real_, np_distance = NA_real_, folds_failed = NA_integer_,
                              checks = res[[m]]$why, stringsAsFactors = FALSE)
      next
    }
    full <- res[[m]]$fit; rfull <- res[[m]]$app; pooled <- res[[m]]$pooled; failed <- res[[m]]$failed
    fixed <- .sx_fixed_time(full); shown <- if (fixed) it else ig
    fits[[m]] <- full
    for (k in seq_len(folds)) {
      te <- fold == k
      if (anyNA(pooled[te, ])) next                     # the fold failed
      bk <- .scan_brier_curve(f$time[te], f$status[te], pooled[te, ig, drop = FALSE], grid, cause)
      foldibs[m, k] <- .scan_integrate(grid, bk[, 1L])
    }
    ll <- .scan_loglik(full)
    ibs <- ipa <- aucm <- calm <- NA_real_
    if (failed == 0L) pooled_t[[m]] <- pooled[, it, drop = FALSE]
    if (failed == 0L && !fixed) {
      bm <- .sx_measures(f$time, f$status, pooled[, ig, drop = FALSE], grid, cause)
      bc <- unname(bm[, 1:2, drop = FALSE])
      iauc[m] <- .scan_mean_curve(grid, bm[, "auc"])
      ibs <- .scan_integrate(grid, bc[, 1L]); ibs0 <- .scan_integrate(grid, bc[, 2L])
      ipa <- .sx_ew("complement", .sx_ew("div", ibs, ibs0))
      bcurve[[m]] <- data.frame(model = cd$name, time = grid, brier_cv = bc[, 1L], brier_null = bc[, 2L])
    }
    npd <- .sx_reduce("maxabs", .sx_ew("sub", .sx_colmeans(rfull[, shown, drop = FALSE]), np_grid[shown]))
    rows[[m]] <- data.frame(model = cd$name, family = cd$family, likelihood = cd$lik, fitted = TRUE, converged = .scan_converged(full),
                            loglik = ll[1L], npar = ll[2L], ibs_cv = ibs, ipa_cv = ipa, auc_cv = aucm, calib_cv = calm,
                            np_distance = npd, folds_failed = failed, checks = .scan_checks(full, cd, n, has_x), stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  if (!any(tab$fitted)) stop("model_scan(): no model could be compared. ", paste0("Model '", tab$model, "' ", tab$checks, collapse = ". "), call. = FALSE)
  # the measures at the times, from the pooled out-of-fold predictions of all models together, as compare_models() computes them
  # (standard errors by se =, clusters kept together, paired differences from the model with the lowest Brier score at each time)
  tab$iauc_cv <- if ("auc" %in% measures) iauc else NA_real_
  if (!"brier" %in% measures) tab$ipa_cv <- NA_real_
  tab$ici_cv <- NA_real_
  per_time <- threshold <- NULL
  has <- !vapply(pooled_t, is.null, logical(1))
  if (any(has)) {
    app_t <- lapply(res, function(r) if (r$fitted) r$app[, it, drop = FALSE])
    clc <- if (!is.null(group)) .assess_design(NULL, group, NULL, n, "model_scan")$cl
    cens <- if (se == "estimated") .assess_weights(NULL, f$time, f$status, NULL, times, cause, n, FALSE)$cens
    A <- .assess_table(nms, f$time, f$status, times, cause, app_t, pooled_t, 10L, clc, cens, measures)
    if ("d" %in% measures) A <- .sx_d_columns(A, nms, f$time, f$status, times, cause, app_t, pooled_t, group)
    A <- A[A$model %in% nms[has], c("model", "time", grep("_cv$", names(A), value = TRUE)), drop = FALSE]
    names(A)[names(A) == "calib_error_cv"] <- "calib_cv"
    rownames(A) <- NULL
    per_time <- A
    mean_of <- function(col, name) { v <- .sx_reduce("mean", A[[col]][A$model == name], TRUE); if (is.nan(v)) NA_real_ else v }
    for (m in which(has)) {
      i <- which(tab$model == nms[m])
      if ("auc" %in% measures) tab$auc_cv[i] <- mean_of("auc_cv", nms[m])
      if ("calibration" %in% measures) { tab$calib_cv[i] <- mean_of("calib_cv", nms[m]); tab$ici_cv[i] <- mean_of("ici_cv", nms[m]) }
    }
    if ("threshold" %in% measures) {
      threshold <- .sx_threshold_compare(nms, f$time, f$status, times, cause, app_t, pooled_t, sort(unique(as.double(cutoffs))))
      threshold <- threshold[threshold$model %in% nms[has], c("model", "time", "cutoff", grep("_cv$", names(threshold), value = TRUE)), drop = FALSE]
      rownames(threshold) <- NULL
    }
  }
  # AIC within the group of models with a full likelihood of the same data
  full_lik <- tab$likelihood == "full" & tab$fitted & is.finite(tab$loglik)
  tab$aic <- ifelse(full_lik, .sx_aic(tab$loglik, tab$npar), NA_real_)
  tab$delta_aic <- if (any(full_lik)) .sx_ew("sub", tab$aic, .sx_reduce("min", tab$aic, TRUE)) else NA_real_
  # ranking on the cross-validated integrated Brier score, with the paired standard error of the
  # difference from the best model over the folds (one-standard-error rule, Hastie et al. 2009)
  loss <- ifelse(tab$fitted, tab$ibs_cv, NA_real_)
  rr <- .C(SX_rank_one_se, as.integer(M), as.integer(folds), as.double(loss), .rm(foldibs), rank = integer(M), diff = double(M),
           se = double(M), equivalent = integer(M), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(rr$rc, "ranking")
  fin <- is.finite(loss)
  tab$rank <- ifelse(fin, rr$rank, NA_integer_)
  tab$diff_best <- ifelse(fin, rr$diff, NA_real_)
  tab$se_diff <- ifelse(fin & !is.nan(rr$se), rr$se, NA_real_)
  tab$equivalent <- ifelse(fin, rr$equivalent == 1L, NA)
  o <- order(is.na(tab$rank), tab$ibs_cv)                 # the order of the score itself, as the figure; the rule is in rank and equivalent
  tab <- tab[o, , drop = FALSE]; rownames(tab) <- NULL
  effects <- NULL
  if (goal == "effect") {
    for (m in seq_len(M)) {
      if (is.null(fits[[m]])) next
      e <- tryCatch(estimates(fits[[m]]), error = function(e) NULL)
      if (is.null(e) || !"role" %in% names(e)) next
      e <- e[e$role == "beta" & (is.na(e$cause) | e$cause == cause), , drop = FALSE]
      if (!nrow(e)) next
      effects <- rbind(effects, data.frame(model = cand[[m]]$name, term = e$term, scale = sub("^log ", "", e$scale), estimate = e$exp_estimate,
                                           lower = e$exp_lower, upper = e$exp_upper, p = e$p, stringsAsFactors = FALSE))
    }
  }
  counts <- table(factor(f$status, levels = 0:K))
  ModelScan(model_call = cl, settings = .sx_settings(), type = type, K = as.integer(K), cause = cause, goal = goal, depth = depth,
            times = times, grid = grid, folds = folds, seed = as.integer(seed), rng = if (.seed_core(seed)) "core" else "R", n = as.integer(n),
            counts = as.integer(counts), plateau = plateau, table = tab,
            per_time = per_time, measures = measures, threshold = threshold,
            brier = if (length(bcurve)) do.call(rbind, bcurve) else NULL, effects = effects, fits = fits,
            nonparametric = data.frame(time = at, risk = np_grid), data = data, time = as.double(f$time), status = as.integer(f$status),
            cluster_var = if (frail) .frailty_var_name(f$frailty_var) else NULL)
}

# ----------------------------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------------------------
.scan_lines <- function(x, top = 10L, detail = FALSE) {
  tab <- x@table
  what <- if (x@type == "single") "one event type" else paste0("competing risks, ", x@K, " causes, cause of interest ", x@cause)
  cnt <- x@counts
  ev_text <- if (x@type == "single") paste0("events: ", cnt[2L]) else paste0(paste0("cause ", seq_len(x@K), ": ", cnt[-1L]), collapse = "   ")
  meas <- x@measures
  at <- c(if ("auc" %in% meas) "AUC", if ("calibration" %in% meas) "calibration error and ICI", if ("d" %in% meas) "D and R2_D",
          if ("threshold" %in% meas) "values at the cutoffs")
  out <- c(paste0("Model scan: ", what),
           paste0("  Subjects: ", x@n, "   censored: ", cnt[1L], "   ", ev_text),
           paste0("  Models fitted: ", sum(tab$fitted), " of ", nrow(tab), "   depth: ", x@depth, "   ", x@folds, "-fold cross-validation"),
           paste0("  Integrated Brier score", if ("auc" %in% meas) " and time-averaged AUC (iAUC)", " over (0, ", format(signif(max(x@grid), 3L)), "]",
                  if (length(at)) paste0("; ", paste(at, collapse = ", "), " at t = ", paste(vapply(x@times, format, ""), collapse = ", "))))
  if (x@type == "single" && x@plateau) out <- c(out, "  The Kaplan-Meier curve levels off: cure models were included.")
  cv <- tryCatch(x@cluster_var, error = function(e) NULL)
  if (!is.null(cv))
    out <- c(out, paste0("  Shared frailty (", cv, "): folds of whole clusters; predictions for a new cluster (frailty integrated out)"))
  late <- .sx_cmp("gt", max(x@grid), max(x@time))          # a horizon without subjects under observation: no order can be read from the scores
  sh <- tab[tab$fitted, , drop = FALSE]
  if (!detail && nrow(sh) > top) sh <- sh[seq_len(top), , drop = FALSE]
  if (nrow(sh)) {
    df <- data.frame(model = sh$model, IBS = .num(sh$ibs_cv, 4L), `from best (SE)` = .scan_from_best(sh), `near best` = .scan_near(sh),
                     `IPA %` = .num(.sx_ew("mul", 100, sh$ipa_cv), 1L), AUC = .num(sh$auc_cv, 3L), iAUC = .num(sh$iauc_cv %||% rep(NA_real_, nrow(sh)), 3L), calib = .num(sh$calib_cv, 3L),
                     ICI = .num(sh$ici_cv %||% rep(NA_real_, nrow(sh)), 3L), dAIC = .num(sh$delta_aic, 1L), checks = sh$checks, check.names = FALSE, stringsAsFactors = FALSE)
    drop <- c(if (!"brier" %in% meas) "IPA %", if (!"auc" %in% meas) c("AUC", "iAUC"), if (!"calibration" %in% meas) c("calib", "ICI"))
    df <- df[, setdiff(names(df), drop), drop = FALSE]
    out <- c(out, "", "Cross-validated prediction, the smallest error (IBS) first", .table_lines(df))
    if (!detail && sum(tab$fitted) > top) out <- c(out, paste0("  ... and ", sum(tab$fitted) - top, " more (summary() shows all)"))
  }
  show_models <- sh$model
  pt <- x@per_time
  if ("d" %in% x@measures && !is.null(pt)) {
    d <- pt[pt$model %in% show_models, , drop = FALSE]
    d <- d[order(match(d$model, show_models)), , drop = FALSE]
    out <- c(out, "", "Royston-Sauerbrei D and R2_D, cross-validated",
             .table_lines(data.frame(model = d$model, time = format(d$time), D = .num(d$d_cv, 3L), R2_D = .num(d$r2_d_cv, 3L), stringsAsFactors = FALSE)))
  }
  if (!is.null(x@threshold)) {
    th <- x@threshold[x@threshold$model %in% show_models, , drop = FALSE]
    th <- th[order(match(th$model, show_models)), , drop = FALSE]
    out <- c(out, "", "Values at the risk cutoffs, cross-validated",
             .table_lines(data.frame(model = th$model, time = format(th$time), cutoff = format(th$cutoff), positive = .num(th$positive_cv, 3L),
                                     sensitivity = .num(th$sensitivity_cv, 3L), specificity = .num(th$specificity_cv, 3L),
                                     PPV = .num(th$ppv_cv, 3L), NPV = .num(th$npv_cv, 3L), stringsAsFactors = FALSE)))
  }
  out <- c(out, "", "Reading", .scan_reading(x, tab, late))
  if (!is.null(x@effects)) {
    e <- x@effects
    if (!detail) e <- e[e$model %in% show_models, , drop = FALSE]
    e <- e[order(match(e$model, tab$model)), , drop = FALSE]
    out <- c(out, "", "Effects of the covariates by model (exp(coefficient), 95% CI; the scale names the ratio of each model)",
             .table_lines(data.frame(model = e$model, term = e$term, scale = e$scale, estimate = .num(e$estimate, 3L),
                                     ci = .ci_text(e$lower, e$upper, 3L), p = .pval(e$p), stringsAsFactors = FALSE)))
  }
  c(out, "", "Columns", .scan_columns(x, tab), "", "NOTE: confidence intervals of a model chosen from this table do not account for the choice.")
}

.scan_near <- function(tab) ifelse(is.na(tab$equivalent), "-", ifelse(tab$equivalent, "yes", "no"))
.scan_from_best <- function(tab) ifelse(!is.finite(tab$diff_best), "-", ifelse(tab$diff_best == 0, "best", paste0(.num(tab$diff_best, 4L), " (", .num(tab$se_diff, 4L), ")")))
.scan_wrap <- function(txt, exdent = 4L) unlist(lapply(txt, strwrap, width = 110L, indent = 2L, exdent = exdent))

# what the table says, in words
.scan_reading <- function(x, tab, late) {
  out <- character()
  eq <- tab$model[tab$equivalent %in% TRUE]
  if (late)
    out <- c(out, paste0("NOT RELIABLE: the horizon (", format(signif(max(x@grid), 3L)), ") is beyond the last observed time (", format(max(x@time)),
                         "), where nobody is under observation: neither the scores nor the order of the models can be interpreted. Give a horizon up to that time."))
  else if (length(eq) > 1L)
    out <- c(out, paste0(length(eq), " models cannot be told apart by their prediction (near best = yes: at most one standard error from the best): ", paste(eq, collapse = "; "),
                         ". Choose among them on the question, the assumptions and simplicity."))
  else if (length(eq) == 1L)
    out <- c(out, paste0("Best prediction: ", eq, if (sum(is.finite(tab$ibs_cv)) > 1L) "; the others are more than one standard error worse."
                                                  else " (the only model with a cross-validated score)."))
  fixed <- tab$model[tab$fitted & vapply(tab$model, function(m) .sx_fixed_time(x@fits[[m]]), NA)]
  if (length(fixed))
    out <- c(out, paste0("No integrated score and no rank for ", paste(fixed, collapse = "; "), ": a model of the risk at chosen times gives no risk between them. Compare its ",
                         "Brier score, AUC and calibration at the times: as.data.frame(x, what = \"per_time\")."))
  far <- x@times[.sx_cmp("gt", x@times, max(x@time))]
  if (length(far) && any(c("auc", "calibration", "d", "threshold") %in% x@measures))
    out <- c(out, paste0("NOT RELIABLE: t = ", paste(vapply(far, format, ""), collapse = ", "), " is beyond the last observed time (", format(max(x@time)),
                         "): the columns that are means over the times include it. Give times up to the last observed time."))
  best_ipa <- suppressWarnings(max(tab$ipa_cv, na.rm = TRUE))
  if (!late && is.finite(best_ipa) && best_ipa < 0.01)
    out <- c(out, paste0("No model predicts clearly better than no covariates (largest IPA ", .num(.sx_ew("mul", 100, best_ipa), 1L), "%): the covariates carry little prognostic information here.",
                         if (x@goal != "effect") " Compare the models on their effects (goal = \"effect\"), not on prediction."))
  else if (!late && is.finite(best_ipa)) {
    weak <- tab$model[tab$equivalent %in% TRUE & is.finite(tab$ipa_cv) & tab$ipa_cv <= 0]
    if (length(weak))
      out <- c(out, paste0("Predicts no better than no covariates (IPA 0 or below), although near the best: ", paste(weak, collapse = "; "),
                           ". The difference from the best has a large standard error; it is not small."))
  }
  eqa <- tab[tab$equivalent %in% TRUE & is.finite(tab$delta_aic), , drop = FALSE]
  if (!late && nrow(eqa) > 1L && any(eqa$delta_aic > 10))
    out <- c(out, paste0("Among the models near the best, AIC clearly disfavours ", paste(eqa$model[eqa$delta_aic > 10], collapse = "; "),
                         " (dAIC > 10): similar predictions, but a worse description of the data."))
  ph_bad <- tab$model[tab$fitted & grepl("PH doubtful", tab$checks, fixed = TRUE)]
  if (length(ph_bad)) {
    one <- ph_bad[vapply(ph_bad, function(m) inherits(x@fits[[m]], "S7_object"), NA)]      # not the coherent combination of several models
    out <- c(out, paste0("Proportional hazards are doubtful for ", paste(ph_bad, collapse = "; "),
                         if (length(one)) paste0(": time_effects(x@fits[[\"", one[1L], "\"]]) shows how the effects change over time"), "."))
  }
  if (any(grepl("sum of CIFs > 1", tab$checks, fixed = TRUE)))
    out <- c(out, paste0("sum of CIFs > 1: for these subjects the model gives incidences of all causes that add up to more than 1, which is impossible; ",
                         "do not use such a fit for their absolute risks (directcif(estimation = \"constrained\") keeps the sum at most 1)."))
  if (x@type == "competing")
    out <- c(out, paste0("Cause-specific models describe the rate of the event, Fine-Gray and direct models its cumulative incidence (the risk): for the effect of a covariate on the rate ",
                         "use the first, on the risk the second", if (x@goal != "effect") " (goal = \"effect\" shows the effects in every model)", "."))
  nf <- which(!tab$fitted)
  if (length(nf)) out <- c(out, paste0("Not fitted: ", tab$model[nf], ": ", sub("[.]$", "", tab$checks[nf]), "."))
  .scan_wrap(out)
}

# what the columns of the table are
.scan_columns <- function(x, tab) {
  m <- x@measures
  .scan_wrap(c("IBS: error of the predicted risk, averaged over time (integrated Brier score; smaller is better).",
    "from best (SE): IBS minus that of the best model, and its standard error over the folds; near best: at most one standard error.",
    if ("brier" %in% m) "IPA %: gain over a prediction without covariates (larger is better; 0 = no gain, negative = worse).",
    if ("auc" %in% m) "AUC: probability that a subject with the event by t has the higher predicted risk (0.5 = chance), mean over the times; iAUC: averaged over the whole range.",
    if ("calibration" %in% m) "calib, ICI: mean absolute difference between predicted and observed risk, in ten risk groups and by a smooth curve, mean over the times (smaller is better).",
    if (any(is.finite(tab$aic))) paste0("dAIC: AIC minus the smallest, for models with a full likelihood of the same data (",
      if (x@type == "single") "parametric and cure models" else "parametric cause-specific, joint and constrained direct models", "); the others have no comparable likelihood (-)."),
    if (any(grepl("constant effects not tested", tab$checks, fixed = TRUE)))
      "checks: constant effects not tested = the model assumes covariate effects that do not change with time, and no test of this is made here; it is not a finding against the model."))
}

S7::method(print, ModelScan) <- function(x, ...) { cat(.scan_lines(x, detail = FALSE), sep = "\n"); invisible(x) }
S7::method(summary, ModelScan) <- function(object, ...) { cat(.scan_lines(object, detail = TRUE), sep = "\n"); invisible(object) }
S7::method(as.data.frame, ModelScan) <- function(x, row.names = NULL, optional = FALSE, what = c("table", "per_time", "threshold"), ...) {
  what <- match.arg(what)
  v <- switch(what, table = x@table, per_time = x@per_time, threshold = x@threshold)
  if (is.null(v)) stop("as.data.frame(what = \"", what, "\"): not computed in this scan", call. = FALSE)
  v
}

# the note under the ranking: what the symbols, bars and line are
.scan_note <- function(all_equal, interval, reference) {
  said <- c("Filled circles: models within one standard error of the best", if (!all_equal) "open circles: the others",
            if (interval) "bars: standard error of the difference from the best", if (reference) "dotted line: the best model")
  paste0(paste(said, collapse = "; "), ".")
}
# long names of models for a legend: the middle is left out, because the ends tell the models apart; full names where two would be equal
.scan_short <- function(s, n = 34L) {
  k <- (n - 3L) %/% 2L
  out <- ifelse(nchar(s) > n, paste0(substr(s, 1L, n - 3L - k), "...", substr(s, nchar(s) - k + 1L, nchar(s))), s)
  if (anyDuplicated(out)) s else out
}
.scan_top <- function(x, top) {
  if (!is.numeric(top) || length(top) != 1L || !is.finite(top) || top < 1 || top != trunc(top)) stop("top must be a whole number, 1 or larger", call. = FALSE)
  tab <- x@table[x@table$fitted & is.finite(x@table$ibs_cv), , drop = FALSE]
  utils::head(tab$model, top)
}

S7::method(plot, ModelScan) <- function(x, which = c("ranking", "fit", "brier", "calibration"), top = 4L, legend = TRUE, reference = TRUE,
                                        interval = TRUE, col = NULL, lwd = 2, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto,
                                        ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  which <- match.arg(which, several.ok = TRUE)
  pal <- if (is.null(col)) c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9") else col
  if (is.numeric(top) && isTRUE(top > 6)) pal <- rep_len(pal, top) else pal <- rep_len(pal, 6L)
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
  if (length(which) > 1L) graphics::par(mfrow = c(ceiling(length(which) / 2), min(2L, length(which))))
  base_mar <- c(if (isTRUE(legend)) 7 else 4.1, 4.1, 2.6, 1.1)
  short <- .scan_short
  ranked <- x@table$equivalent[x@table$fitted & is.finite(x@table$ibs_cv)] %in% TRUE
  note <- if (identical(which, "ranking") && length(ranked)) .scan_note(all(ranked), interval, reference)
  lb <- .sx_text_set(list(title = NULL, sub = NULL, xlab = NULL, ylab = NULL), title, subtitle, xlab, ylab, caption, note)
  .sx_outer_open(lb)
  # the legend of each panel sits in the panel's own margin below the axis title (never over the data)
  leg <- function(pos, labels, ...) if (isTRUE(legend)) .sx_legend_below(short(labels), cex = 0.7, ncol = 2, ...)
  pick <- function(u, d) if (inherits(u, "sx_auto")) d else if (is.null(u)) "" else u
  ylab_risk <- if (x@type == "single") "Probability of the event" else paste("Cumulative incidence of cause", x@cause)
  for (w in which) {
    if (w == "ranking") {
      tab <- x@table[x@table$fitted & is.finite(x@table$ibs_cv), , drop = FALSE]
      tab <- tab[order(tab$ibs_cv, decreasing = TRUE), , drop = FALSE]
      if (!nrow(tab)) next
      se <- ifelse(is.finite(tab$se_diff), tab$se_diff, 0)
      lo <- .sx_ew("sub", tab$ibs_cv, se); hi <- .sx_ew("add", tab$ibs_cv, se)
      lab <- short(tab$model, 34L)
      graphics::par(mar = c(4.1, min(16, max(6, max(nchar(lab)) * 0.42)), 2.6, 1.1))
      .sx_canvas(list(...), tab$ibs_cv, seq_len(nrow(tab)), xlim = range(c(lo, hi)), yaxt = "n", pch = ifelse(tab$equivalent %in% TRUE, 19, 1),
                     col = ifelse(tab$equivalent %in% TRUE, pal[1L], "grey40"), xlab = pick(xlab, "Integrated Brier score"),
                     ylab = if (is.null(ylab) || inherits(ylab, "sx_auto")) "" else ylab, main = "Ranking")
      if (interval) graphics::segments(lo, seq_len(nrow(tab)), hi, seq_len(nrow(tab)), col = "grey60")
      graphics::axis(2, at = seq_len(nrow(tab)), labels = lab, las = 1, cex.axis = 0.7)
      if (reference) graphics::abline(v = min(tab$ibs_cv), lty = 3, col = "grey60")
      graphics::par(mar = base_mar)
    } else if (w == "fit") {
      graphics::par(mar = base_mar)
      mods <- .scan_top(x, top)
      tg <- .sx_seq(0, max(x@grid), 60L)[-1L]
      npv <- .scan_np(x@time, x@status, x@cause, tg)
      avg <- lapply(mods, function(m) { rk <- .scan_risk_any(x, x@fits[[m]], m, tg); if (is.null(rk)) NULL else .sx_colmeans(rk) })
      ymax <- max(c(npv, unlist(avg), 1e-6), na.rm = TRUE) * 1.1
      .sx_canvas(list(...), tg, npv, type = "n", xlim = c(0, max(x@grid)), ylim = c(0, ymax),
                     xlab = pick(xlab, "Time"), ylab = pick(ylab, ylab_risk), main = "Fit: average prediction")
      graphics::lines(c(0, tg), c(0, npv), type = "s", lwd = lwd, col = "black")
      for (i in seq_along(mods)) if (!is.null(avg[[i]])) graphics::lines(tg, avg[[i]], col = pal[i], lwd = lwd, lty = i + 1L)
      leg("topleft", c(if (x@type == "single") "Kaplan-Meier" else "Aalen-Johansen", mods),
          col = c("black", pal[seq_along(mods)]), lty = c(1, seq_along(mods) + 1L), lwd = 2)
    } else if (w == "brier") {
      graphics::par(mar = base_mar)
      b <- x@brier; mods <- .scan_top(x, top)
      if (is.null(b)) next
      b <- b[b$model %in% mods, , drop = FALSE]
      gm <- .sx_group_means(b$brier_null, b$time); b0 <- data.frame(time = gm$group, brier_null = gm$mean)
      .sx_canvas(list(...), b0$time, b0$brier_null, type = "l", lty = 3, lwd = 2, col = "grey40", ylim = c(0, max(c(b$brier_cv, b0$brier_null), na.rm = TRUE)),
                     xlab = pick(xlab, "Time"), ylab = pick(ylab, "Brier score (cross-validated)"), main = "Prediction error")
      for (i in seq_along(mods)) { bi <- b[b$model == mods[i], ]; graphics::lines(bi$time, bi$brier_cv, col = pal[i], lwd = lwd, lty = i + 1L) }
      leg("bottomright", c("no covariates", mods), col = c("grey40", pal[seq_along(mods)]), lty = c(3, seq_along(mods) + 1L), lwd = 2)
    } else if (w == "calibration") {
      graphics::par(mar = base_mar)
      mods <- .scan_top(x, top); t0 <- x@times[ceiling(length(x@times) / 2)]
      .sx_canvas(list(...), c(0, 1), c(0, 1), type = "n", xlab = pick(xlab, "Predicted risk"), ylab = pick(ylab, "Observed risk"),
                     main = paste0("Calibration, t = ", format(t0)))
      if (reference) graphics::abline(0, 1, lty = 2, col = "grey50")
      for (i in seq_along(mods)) {
        rk <- .scan_risk_any(x, x@fits[[mods[i]]], mods[i], t0)
        if (is.null(rk)) next
        cal <- tryCatch(calibration(x@time, x@status, rk[, 1L], t0, x@cause, 10L), error = function(e) NULL)
        if (!is.null(cal)) graphics::points(cal$predicted, cal$observed, col = pal[i], pch = 15 + (i - 1L) %% 11L, lty = i + 1L, type = "b")
      }
      leg("topleft", mods, col = pal[seq_along(mods)], pch = 15 + (seq_along(mods) - 1L) %% 11L, lty = seq_along(mods) + 1L)
    }
  }
  .sx_outer_close(lb)
  invisible(x)
}

# risk of the scanned cause for the subjects of the scan, at the times tg
.scan_risk_any <- function(x, fit, name, tg) {
  if (is.null(fit)) return(NULL)
  nd <- x@data
  cand <- .scan_candidates(x@type, x@cause, "full", 1e6L, TRUE, x@K)
  own <- identical(x@table$family[match(name, x@table$model)], "user")      # a model of the user may have the name of a candidate
  cd <- if (own) list() else Filter(function(c) c$name == name, cand)
  risk <- if (length(cd)) cd[[1L]]$risk else .scan_user_risk(x@type, x@cause)
  tryCatch(risk(fit, nd, tg), error = function(e) NULL)
}

# ----------------------------------------------------------------------------------------------
# report(): one self-contained HTML file
# ----------------------------------------------------------------------------------------------
#' @rdname model_scan
#' @export
report <- S7::new_generic("report", "x", function(x, file = NULL, ...) S7::S7_dispatch())

.b64 <- function(raw) {
  tb <- strsplit("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", "")[[1L]]
  v <- as.integer(raw); n <- length(v); pad <- (3L - n %% 3L) %% 3L
  v <- c(v, rep(0L, pad)); m <- matrix(v, nrow = 3L)
  b <- m[1L, ] * 65536L + m[2L, ] * 256L + m[3L, ]
  ch <- rbind(tb[b %/% 262144L + 1L], tb[(b %/% 4096L) %% 64L + 1L], tb[(b %/% 64L) %% 64L + 1L], tb[b %% 64L + 1L])
  s <- paste(ch, collapse = "")
  if (pad) substr(s, nchar(s) - pad + 1L, nchar(s)) <- strrep("=", pad)
  s
}

.scan_refs <- function(keys) {
  full <- vapply(.bib[intersect(keys, names(.bib))], `[[`, character(1), 2L)
  sort(unname(full))
}

.html_text <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", as.character(s))))
.html_table <- function(df) {
  esc <- .html_text
  h <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
  b <- vapply(seq_len(nrow(df)), function(i) paste0("<tr>", paste0("<td>", esc(unlist(df[i, ])), "</td>", collapse = ""), "</tr>"), "")
  paste0("<table>", h, paste(b, collapse = ""), "</table>")
}

S7::method(report, ModelScan) <- function(x, file = NULL, width = 7, height = 5, ...) {
  .sx_check_args()
  file <- .rp_file(file, width, height)
  meas <- x@measures
  img <- function(which) {
    tf <- tempfile(fileext = ".png")
    grDevices::png(tf, width = width, height = height, units = "in", res = 110)
    ok <- tryCatch({ plot(x, which = which); TRUE }, error = function(e) FALSE)
    grDevices::dev.off()
    if (!ok || !file.exists(tf)) return("")
    on.exit(unlink(tf))
    paste0("<img alt='", which, "' src='data:image/png;base64,", .b64(readBin(tf, "raw", file.info(tf)$size)), "'/>")
  }
  tab <- x@table
  show <- data.frame(model = tab$model, family = tab$family, `near best` = .scan_near(tab),
                     IBS = .num(tab$ibs_cv, 4L), diff = .num(tab$diff_best, 4L), SE = .num(tab$se_diff, 4L),
                     `IPA %` = .num(.sx_ew("mul", 100, tab$ipa_cv), 1L), AUC = .num(tab$auc_cv, 3L), calibration = .num(tab$calib_cv, 3L),
                     `distance to non-parametric` = .num(tab$np_distance, 3L), dAIC = .num(tab$delta_aic, 1L),
                     checks = tab$checks, check.names = FALSE)
  show <- show[, setdiff(names(show), c(if (!"brier" %in% meas) "IPA %", if (!"auc" %in% meas) "AUC", if (!"calibration" %in% meas) "calibration")), drop = FALSE]
  refs <- .scan_refs(c("graf1999", "gerds2006", if ("brier" %in% meas) "kattan2018", if ("auc" %in% meas) c("blanche2013", "heagerty2005"),
                         if ("calibration" %in% meas) c("gerds2014", "austin2020"), if ("d" %in% meas) "collett2015", if ("threshold" %in% meas) "heagerty2000",
                         "hastie2009", "akaike1974", "burnham2002",
                         if (x@type == "competing") c("putter2007", "latouche2013"),
                         if (any(x@table$model == "coherent Fine-Gray")) .topics$cif_coherent,
                         if (!is.null(tryCatch(x@cluster_var, error = function(e) NULL))) c("clayton1978", "klein1992"),
                         # forests, penalised models and models of the user: the references of their own methods
                         unlist(lapply(x@fits[x@table$model[x@table$family %in% c("random forest", "penalised", "user")]],
                                       function(fit) if (inherits(fit, "S7_object")) tryCatch(.method_keys(fit), error = function(e) NULL)))))
  scored <- c(paste0("the integrated Brier score over (0, ", format(signif(max(x@grid), 3L)), "] with inverse probability of censoring weights ",
                     "(Graf et al. 1999; Gerds and Schumacher 2006)"),
              if ("brier" %in% meas) "the index of prediction accuracy (IPA, 1 minus the ratio to the model without covariates; Kattan and Gerds 2018)",
              if ("auc" %in% meas) "the time-dependent AUC (Blanche et al. 2013)",
              if ("calibration" %in% meas) paste0("the calibration error (size-weighted mean absolute difference between predicted and observed risk in ",
                                                  "ten risk groups; Gerds et al. 2014)"),
              if ("d" %in% meas) "D and R2_D of Royston and Sauerbrei (Collett 2015, Section 3.12.1)",
              if ("threshold" %in% meas) "the sensitivity, specificity and predictive values at the risk cutoffs (Heagerty et al. 2000)")
  listed <- if (length(scored) == 1L) scored else paste(paste(scored[-length(scored)], collapse = ", "), "and", scored[length(scored)])
  methods <- paste0(
    "<p>Every candidate model was fitted to the full data and in ", x@folds, "-fold cross-validation (",
    if (is.null(tryCatch(x@cluster_var, error = function(e) NULL))) "folds stratified by event status"
    else paste0("folds of whole clusters of ", x@cluster_var, "; models with a shared gamma frailty predicted the risk of a ",
                "subject from a new cluster, with the frailty integrated out"),
    "; seed ", x@seed, if (identical(x@rng, "core")) ", generator of the C++ core", "). Prediction was assessed on the pooled out-of-fold predictions of the probability of ",
    if (x@type == "single") "the event" else paste0("cause ", x@cause), ": ", listed, if (any(c("auc", "calibration", "d", "threshold") %in% meas))
      paste0(" at t = ", paste(format(x@times), collapse = ", ")), ". ",
    "The standard error of the difference from the best model is the standard deviation of the fold-wise differences ",
    "divided by the square root of the number of folds; models within one standard error of the best are marked as near the best ",
    "(one-standard-error rule; Hastie et al. 2009, Section 7.10). AIC (Akaike 1974) is reported only for the models with a full ",
    "likelihood of the same data. The distance to the non-parametric estimate is the largest absolute difference between the ",
    "average predicted risk and the ", if (x@type == "single") "Kaplan-Meier" else "Aalen-Johansen", " estimate on the evaluation grid.</p>")
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX model scan</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}",
            "table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right}",
            "th:nth-child(-n+2),td:nth-child(-n+2),td:last-child,th:last-child{text-align:left}pre{background:#f6f6f6;padding:1em;overflow-x:auto}",
            "img{max-width:100%}</style></head><body>",
            "<h1>Model scan</h1>", paste0("<p>SurvX ", as.character(utils::packageVersion("SurvX")), ", ", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>"),
            "<h2>Summary</h2>", paste0("<pre>", paste(.html_text(.scan_lines(x, detail = TRUE)), collapse = "\n"), "</pre>"),
            "<h2>All models</h2>", .html_table(show),
            "<h2>Figures</h2>", img("ranking"), img("fit"), img("brier"), img("calibration"),
            if (!is.null(x@per_time)) c("<h2>Measures at each time</h2>", .html_table({
              pt <- x@per_time
              keep <- intersect(c("model", "time", "brier_cv", "brier_se_cv", "brier_diff_p_cv", "ipa_cv", "auc_cv", "auc_se_cv",
                                  "calib_cv", "oe_cv", "ici_cv", "d_cv", "r2_d_cv"), names(pt))
              pt <- pt[, keep, drop = FALSE]
              for (nm in setdiff(keep, c("model", "time")))
                pt[[nm]] <- if (nm == "brier_diff_p_cv") .pval(pt[[nm]]) else .num(pt[[nm]], if (startsWith(nm, "brier")) 4L else 3L)
              pt
            })),
            if (!is.null(x@effects)) c("<h2>Effects of the covariates</h2>", .html_table(within(x@effects, {
              estimate <- .num(estimate, 3L); lower <- .num(lower, 3L); upper <- .num(upper, 3L); p <- .pval(p) }))),
            "<h2>Methods</h2>", methods,
            "<h2>References</h2>", paste0("<p>", refs, "</p>"),
            "</body></html>")
  writeLines(html, file, useBytes = TRUE)
  .rp_done(file)
}
