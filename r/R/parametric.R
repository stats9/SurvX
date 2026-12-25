# Parametric survival regression, parametric cause-specific hazards and the non-parametric hazard.
# The likelihoods, fits, predictions and numerical integration are in the C++ core
# (src/survcore/parametric.hpp, src/survcore/hazard.hpp); this file only prepares data and output.

.par_dists <- c(exponential = 0L, weibull = 1L, gompertz = 2L, lognormal = 3L, loglogistic = 4L, gengamma = 5L, rp = 6L, pwexp = 7L)
.par_label <- c(exponential = "exponential", weibull = "Weibull", gompertz = "Gompertz",
                lognormal = "log-normal", loglogistic = "log-logistic", gengamma = "generalized gamma", rp = "Royston-Parmar spline",
                pwexp = "piecewise exponential")
.par_types <- c(survival = 0L, hazard = 1L, cumhaz = 2L, quantile = 3L, rmst = 4L, mean = 5L)

# the covariate scale of a distribution: PH or AFT, checked against what the distribution supports
.par_scale <- function(dist, scale) {
  allowed <- switch(dist, exponential = c("PH", "AFT"), weibull = c("PH", "AFT"), gompertz = "PH",
                    lognormal = "AFT", loglogistic = "AFT", gengamma = "AFT", rp = "PH", pwexp = "PH")
  if (length(scale) > 1L) stop("scale must be one word, \"PH\" or \"AFT\"", call. = FALSE)
  if (is.null(scale) || is.na(scale)) return(allowed[1L])
  sc <- toupper(scale)
  if (!sc %in% c("PH", "AFT")) stop("scale must be \"PH\" or \"AFT\"", call. = FALSE)
  if (!sc %in% allowed)
    stop("the ", .par_label[[dist]], " distribution is available on the ", paste(allowed, collapse = " and "),
         " scale only (", if (sc == "PH") "proportional hazards" else "accelerated failure time", " was requested)", call. = FALSE)
  sc
}

.par_dist <- function(baseline) {
  if (length(baseline) != 1L || !is.character(baseline) || is.na(baseline))
    stop("baseline must be one name; fit one model per distribution and compare them with AIC(), or use model_scan()", call. = FALSE)
  b <- tolower(baseline)
  if (!b %in% names(.par_dists))
    stop("baseline must be one of ", paste0("\"", names(.par_dists), "\"", collapse = ", "), call. = FALSE)
  b
}

.shape_name <- function(dist, scale, knots = numeric(0)) {
  if (dist == "gengamma") return(c("log(scale)", "Q"))
  if (dist == "rp") return(paste0("gamma", seq_len(length(knots) - 1L)))
  if (dist == "pwexp") {
    if (!length(knots)) return(character(0))
    lo <- .sx_signif(knots, 4L); hi <- c(.sx_signif(knots[-1L], 4L), Inf)
    return(paste0("log rate ratio (", lo, ", ", hi, "]"))
  }
  if (dist == "exponential") character(0) else if (scale == "AFT") "log(scale)" else if (dist == "gompertz") "shape" else "log(shape)"
}

.nshape <- function(dist, knots) {
  switch(dist, exponential = 0L, gengamma = 2L, rp = length(knots) - 1L, pwexp = length(knots), 1L)
}

# names of the shape parameters in anc = list(...) (decision of 2026-12-03): the coefficient name without log(), so
# "shape", "scale", "Q", "gamma1", ...; for the piecewise exponential model "interval2", "interval3", ... (the first interval is
# the reference)
.anc_names <- function(dist, scale, knots) {
  sn <- .shape_name(dist, scale, knots)
  if (!length(sn)) return(character(0))
  if (dist == "pwexp") return(paste0("interval", seq_along(sn) + 1L))
  sub("^log\\((.*)\\)$", "\\1", sn)
}

# rows of data used by the model frame f (rows with missing values, and uninformative interval rows, are left out)
.sx_frame_rows <- function(f, data) {
  rn <- rownames(f$mf)
  if (is.data.frame(data)) match(rn, rownames(data)) else as.integer(rn)
}

# indicator columns of the strata (reference = first stratum, project rule 4): layout of the stratum codes 0..L-1
.par_strata_cols <- function(codes, levels, vars) {
  g <- factor(codes, levels = seq_along(levels) - 1L)
  M <- stats::model.matrix(~ g)[, -1L, drop = FALSE]
  attr(M, "assign") <- NULL; attr(M, "contrasts") <- NULL
  dimnames(M) <- list(NULL, paste0(paste(vars, collapse = ", "), "=", levels[-1L]))
  M
}

.par_nstrata_cols <- function(m) {
  L <- length(m@strata_levels)
  if (L > 1L) L - 1L else 0L
}

# TRUE when the design of a prediction needs more than the covariate columns (strata, shape covariates or an offset)
.par_has_design <- function(m) .par_nstrata_cols(m) > 0L || !is.null(m@anc) || !is.null(m@offset_terms)

# covariates of the shape parameters (flexsurv `anc`; Jackson 2016, J Stat Softw 70(8), sec. 3.3): one block of columns per
# named shape parameter, from a one-sided formula evaluated on the rows used by the model
.par_anc <- function(anc, data, rows, dist, scale, knots) {
  if (is.null(anc)) return(NULL)
  ok <- .anc_names(dist, scale, knots)
  if (!length(ok)) stop("anc: the ", .par_label[[dist]], " model has no shape parameter", call. = FALSE)
  if (!is.list(anc) || !length(anc) || is.null(names(anc)) || any(!nzchar(names(anc))) ||
      !all(vapply(anc, function(x) inherits(x, "formula") && length(x) == 2L, logical(1))))
    stop("anc must be a named list of one-sided formulas, for example anc = list(", ok[1L], " = ~ x)", call. = FALSE)
  if (anyDuplicated(names(anc))) stop("anc: every shape parameter may appear only once", call. = FALSE)
  bad <- setdiff(names(anc), ok)
  if (length(bad))
    stop("anc: ", paste0("'", bad, "'", collapse = ", "), " is not a shape parameter of the ", .par_model_label(dist, scale),
         " model; its shape parameters are ", paste0("'", ok, "'", collapse = ", "), call. = FALSE)
  blocks <- list(); trm <- list(); xl <- list(); ct <- list(); cls <- list()
  for (nm in names(anc)) {
    tt <- stats::terms(anc[[nm]], specials = c("strata", "cluster", "tt", "frailty"), data = data)
    .sx_no_offset(tt)
    if (length(unlist(attr(tt, "specials"))))
      stop("anc: the formula of '", nm, "' may contain ordinary covariates only (no strata(), cluster(), tt() or frailty())", call. = FALSE)
    mf <- tryCatch(stats::model.frame(tt, data, na.action = stats::na.pass),
                   error = function(e) stop("anc: the formula of '", nm, "': ", conditionMessage(e), call. = FALSE))
    M <- stats::model.matrix(tt, mf)
    ctr <- attr(M, "contrasts")
    M <- M[rows, colnames(M) != "(Intercept)", drop = FALSE]
    if (!ncol(M)) stop("anc: the formula of '", nm, "' has no covariate", call. = FALSE)
    if (any(!is.finite(M)))
      stop("anc: the covariates of '", nm, "' have missing or non-finite values in rows used by the model; remove or correct those rows",
           call. = FALSE)
    .sx_check_collinear(M, what = paste0("covariates of the shape parameter '", nm, "'"))
    attr(M, "assign") <- NULL
    blocks[[nm]] <- M; trm[[nm]] <- attr(mf, "terms"); xl[[nm]] <- stats::.getXlevels(tt, mf); ct[[nm]] <- ctr; cls[[nm]] <- attr(attr(mf, "terms"), "dataClasses")
  }
  V <- do.call(cbind, unname(blocks))
  vuse <- matrix(0L, length(ok), ncol(V))
  j0 <- 0L
  for (nm in names(blocks)) {
    k <- ncol(blocks[[nm]]); vuse[match(nm, ok), j0 + seq_len(k)] <- 1L; j0 <- j0 + k
  }
  # the terms are those of the model frame: they keep the bases that depend on the data (poly(), ns(), scale()) for new data
  list(formulas = anc, terms = trm, xlevels = xl, contrasts = ct, classes = cls, columns = names(data), V = V, vuse = vuse,
       block = rep(names(blocks), vapply(blocks, ncol, integer(1))))
}

# the anc columns of new data
.par_anc_new <- function(a, newdata) {
  do.call(cbind, lapply(names(a$terms), function(nm) {
    tt <- stats::delete.response(a$terms[[nm]])
    miss <- .sx_newdata_lacks(all.vars(tt), newdata, environment(tt), a$columns)
    if (length(miss))
      stop("newdata does not have the variable(s) of anc (covariates of the shape parameter '", nm, "'): ",
           paste0("'", miss, "'", collapse = ", "), call. = FALSE)
    mf <- stats::model.frame(tt, newdata, na.action = stats::na.pass, xlev = a$xlevels[[nm]])
    .sx_newdata_rows(nrow(mf), newdata, paste0("anc of '", nm, "'"))
    .sx_newdata_types(a$classes[[nm]], mf)
    M <- stats::model.matrix(tt, mf, contrasts.arg = a$contrasts[[nm]])
    M[, colnames(M) != "(Intercept)", drop = FALSE]
  }))
}

# columns acting on the shape parameters: the anc blocks, then the stratum indicators on every shape parameter (strata are
# layout, docs/PARAM_DIRECT_SIGNATURES.md sec. 2 item 6). Without shape parameters the strata act on the intercept only.
.par_vlayout <- function(dist, knots, Va, vuse_a, S) {
  ns <- .nshape(dist, knots)
  if (ns == 0L || (is.null(Va) && is.null(S))) return(list(V = NULL, vuse = NULL))
  list(V = cbind(Va, S), vuse = cbind(if (!is.null(Va)) vuse_a, if (!is.null(S)) matrix(1L, ns, ncol(S))))
}

# the whole design of a fitted parametric model for new data (NULL: the data of the fit): covariates and stratum
# indicators, offset, shape covariates
.par_design <- function(object, newdata) {
  X <- .sx_some_rows(.sx_newX(object, newdata))
  S <- if (.par_nstrata_cols(object) > 0L)
         .par_strata_cols(.sx_newstrata(object, newdata), object@strata_levels, object@strata_vars) else NULL
  a <- object@anc
  Va <- if (is.null(a)) NULL else if (is.null(newdata)) a$V else .par_anc_new(a, newdata)
  lay <- .par_vlayout(object@dist, object@knots, Va, a$vuse, S)
  list(X = if (is.null(S)) X else cbind(X, S), offset = .sx_newoffset(object, newdata), V = lay$V, vuse = lay$vuse)
}

# a typical design for plots without newdata: typical covariate values (.profile), one row per stratum, shape covariates and
# offset at their mean
.par_profile <- function(m) {
  pf <- .profile(m)
  if (!.par_has_design(m)) return(list(D = list(X = pf$X), labels = "typical covariate values"))
  L <- .par_nstrata_cols(m) + 1L
  X <- pf$X[rep(1L, L), , drop = FALSE]
  S <- if (L > 1L) .par_strata_cols(seq_len(L) - 1L, m@strata_levels, m@strata_vars) else NULL
  a <- m@anc
  Va <- if (is.null(a)) NULL else matrix(.sx_colmeans(a$V), L, ncol(a$V), byrow = TRUE)
  lay <- .par_vlayout(m@dist, m@knots, Va, a$vuse, S)
  off <- if (is.null(m@offset)) NULL else rep(.sx_colmeans(matrix(m@offset, ncol = 1L)), L)
  lab <- paste0("typical covariate values",
                if (L > 1L) paste0(", stratum ", m@strata_levels) else "",
                if (!is.null(a)) ", shape covariates at their mean" else "",
                if (!is.null(off)) ", offset at its mean" else "")
  list(D = list(X = if (is.null(S)) X else cbind(X, S), offset = off, V = lay$V, vuse = lay$vuse), labels = lab)
}

# case weights of the rows of the model frame (rows: their row numbers in data), or NULL
.par_weights <- function(weights, rows, n = NULL) {               # n: the number of rows of data (NULL: not known)
  if (is.null(weights)) return(NULL)
  if (!is.numeric(weights)) stop("weights must be numeric", call. = FALSE)
  if (anyNA(rows) || max(rows) > length(weights) || (!is.null(n) && length(weights) != n)) stop("weights must have one value per row of data", call. = FALSE)
  w <- as.double(weights[rows])
  if (any(!is.finite(w)) || any(w < 0)) stop("weights must be finite and non-negative", call. = FALSE)
  w
}

# the modifiers of a fit (weights, offset, clusters, strata, shape covariates) in the layout of sc_par_fit2
.par_mods <- function(f, data, anc, weights, robust, dist, scale, knots) {
  n <- length(f$time)
  rows <- .sx_frame_rows(f, data)
  w <- .par_weights(weights, rows, if (is.data.frame(data)) nrow(data))
  a <- .par_anc(anc, data, rows, dist, scale, knots)
  S <- if (length(f$strata_levels) > 1L) .par_strata_cols(f$strata, f$strata_levels, f$strata_vars) else NULL
  lay <- .par_vlayout(dist, knots, a$V, a$vuse, S)
  cl <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  list(w = w, off = f$offset, S = S, V = lay$V, vuse = lay$vuse, cl = cl, ncl = if (is.null(cl)) 0L else max(cl) + 1L,
       robust = isTRUE(robust) || !is.null(cl), anc = a)
}

# one fit of sc_par_fit2 (all modifiers): type 0 censored, 1 event, 2 in (time, time2], 3 in (0, time2]
.par_fit2 <- function(time, type, X, dist, scale, knots, entry = NULL, time2 = NULL, mods = NULL, init = NULL,
                      max_iter = 200L, tol = 1e-10) {
  n <- length(time)
  Xf <- if (is.null(mods$S)) X else cbind(X, mods$S)
  p <- ncol(Xf); ns <- .nshape(dist, knots)
  V <- mods$V; nv <- if (is.null(V)) 0L else ncol(V)
  nz <- if (nv) sum(mods$vuse) else 0L
  P <- 1L + p + ns + nz
  if (!is.null(init) && length(init) != P)
    stop("init must have ", P, " values (intercept, covariates, strata, shape parameters, covariates of the shape parameters)",
         call. = FALSE)
  cl <- mods$cl; C <- if (is.null(cl)) n else mods$ncl
  rob <- isTRUE(mods$robust)
  w <- mods$w; off <- mods$off
  r <- .C("SX_par_fit2", as.integer(n), as.integer(p), .par_dists[[dist]], as.integer(scale == "AFT"), 0L,
          as.integer(length(knots)), if (length(knots)) as.double(knots) else double(1),
          as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry),
          as.double(time), as.integer(!is.null(time2)), if (is.null(time2)) double(1) else as.double(time2), as.integer(type), .rm(Xf),
          as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(!is.null(off)), if (is.null(off)) double(1) else as.double(off), 0L, double(1),
          as.integer(nv), if (nv) .rm(V) else double(1), if (nv) as.integer(t(mods$vuse)) else integer(1),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(C),
          as.integer(!is.null(init)), if (is.null(init)) double(P) else as.double(init), as.integer(max_iter), as.double(tol),
          as.integer(rob), theta = double(P), vm = double(P * P), vr = double(if (rob) P * P else 1L),
          sc = double(if (rob) C * P else 1L), info_d = double(3), info_i = integer(4), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "parametric fit")
  sn <- .shape_name(dist, scale, knots)
  zn <- character(0)
  if (nv) for (j in seq_len(ns)) { cj <- colnames(V)[mods$vuse[j, ] == 1L]; if (length(cj)) zn <- c(zn, paste0(sn[j], ":", cj)) }
  nm <- c("(Intercept)", colnames(Xf), sn, zn)
  Vm <- matrix(r$vm, P, P, byrow = TRUE, dimnames = list(nm, nm))
  Vr <- if (rob) matrix(r$vr, P, P, byrow = TRUE, dimnames = list(nm, nm)) else NULL
  Vu <- if (rob) Vr else Vm
  # a fit whose estimates or standard errors are not finite is never reported as converged
  ok <- all(is.finite(r$theta)) && all(is.finite(diag(Vu))) && all(diag(Vu) >= 0) && is.finite(r$info_d[2L])
  list(theta = stats::setNames(r$theta, nm), var = Vu, var_model = Vm,
       loglik = r$info_d[2L], iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]) && ok,
       flags = r$info_i[3L], nevent = r$info_i[4L])
}

# the fitted object of parsurv()
.par_object <- function(cl, f, r, mods, dist, scale, kn, ln, time, status, interval = NULL) {
  ParSurvFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
             coefficients = r$theta, vcov = r$var, loglik = r$loglik, n = length(time),
             nevent = as.integer(r$nevent), iterations = as.integer(r$iterations), converged = isTRUE(r$converged),
             flags = as.integer(r$flags), time = time, status = as.integer(status), X = f$X,
             dist = dist, scale = scale, dist_code = .par_dists[[dist]], aft = as.integer(scale == "AFT"),
             entry = f$entry, loglik_null = ln, event_label = "the event", knots = kn, interval = interval,
             weights = mods$w, offset = mods$off, offset_terms = f$offset_terms, cluster = f$cluster, robust = mods$robust,
             vcov_model = r$var_model, strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars,
             anc = mods$anc)
}

# knots of the spline model (log time, boundary knots at the smallest and largest log event time, internal
# knots at equally spaced quantiles of the log event times, as in flexsurv::flexsurvspline) and cut points of
# the piecewise exponential model (default: quartiles of the event times)
.par_knots <- function(dist, time, status01, df, knots, cuts) {
  if (dist == "rp") {
    lt <- .sx_ew("log", time[status01 == 1L])
    if (length(unique(lt)) < 2L) stop("the spline model needs at least two distinct event times", call. = FALSE)
    if (!is.null(knots)) {
      if (!length(knots) || any(!is.finite(knots) | knots <= 0)) stop("knots must be positive, finite times", call. = FALSE)
      inner <- sort(.sx_ew("log", as.double(knots)))
    } else {
      df <- as.integer(df)
      if (is.na(df) || df < 1L) stop("df must be a whole number of at least 1", call. = FALSE)
      inner <- if (df > 1L) .sx_quantile(lt, .sx_seq(0, 1, df + 1L)[-c(1L, df + 1L)]) else numeric(0)
    }
    b <- range(lt)
    if (any(inner <= b[1L] | inner >= b[2L]))
      stop("internal knots must lie strictly between the smallest and the largest event time", call. = FALSE)
    return(c(b[1L], inner, b[2L]))
  }
  if (dist == "pwexp") {
    if (!is.null(cuts)) {
      cs <- sort(unique(as.double(cuts)))
      if (any(!is.finite(cs) | cs <= 0)) stop("cuts must be positive and finite", call. = FALSE)
      return(cs)
    }
    if (!any(status01 == 1L)) return(numeric(0))                    # the fit stops with the message on missing events
    return(unique(.sx_quantile(time[status01 == 1L], c(0.25, 0.5, 0.75))))
  }
  numeric(0)
}

# one fit in the C++ core; status01 is 0/1
.par_fit <- function(time, status01, entry, X, dist, scale, init = NULL, max_iter = 200L, tol = 1e-10, knots = numeric(0)) {
  n <- length(time); p <- ncol(X)
  P <- 1L + p + .nshape(dist, knots)
  r <- .C("SX_par_fit", as.integer(n), as.integer(p), .par_dists[[dist]], as.integer(scale == "AFT"),
          as.integer(length(knots)), if (length(knots)) as.double(knots) else double(1),
          as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry),
          as.double(time), as.integer(status01), .rm(X), as.integer(!is.null(init)),
          if (is.null(init)) double(P) else as.double(init), as.integer(max_iter), as.double(tol),
          theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "parametric fit")
  nm <- c("(Intercept)", colnames(X), .shape_name(dist, scale, knots))
  V <- matrix(r$var, P, P, byrow = TRUE, dimnames = list(nm, nm))
  # a fit whose estimates or standard errors are not finite is never reported as converged
  ok <- all(is.finite(r$theta)) && all(is.finite(diag(V))) && all(diag(V) >= 0) && is.finite(r$info_d[2L])
  list(theta = stats::setNames(r$theta, nm), var = V,
       loglik = r$info_d[2L], iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]) && ok,
       flags = r$info_i[3L], nevent = r$info_i[4L])
}

#' Parametric survival regression
#'
#' @description
#' Fits a fully parametric model for the time to a single event: exponential, Weibull, Gompertz,
#' log-normal, log-logistic, generalized gamma, piecewise exponential, or a flexible spline model
#' (Royston-Parmar), under right censoring and, optionally, delayed entry or interval censoring.
#' Covariates act on the hazard (proportional hazards, \code{scale = "PH"}) or on the time scale
#' (accelerated failure time, \code{scale = "AFT"}); covariates may also act on the shape parameters
#' (\code{anc}). Case weights, a robust (sandwich) variance with or without clusters, a stratified
#' baseline (\code{strata()}) and a known offset (\code{offset()}) are available.
#'
#' \strong{Use it when} the shape of the hazard over time matters, smooth predicted curves are
#' wanted, survival must be extrapolated beyond follow-up (health economics), or time ratios
#' (how much longer or shorter the time to the event is) are the effect of interest.
#' \strong{Use something else when}
#' \itemize{
#'   \item only the covariate effects matter and no assumption on the baseline is wanted:
#'     \code{\link{cox}};
#'   \item there are competing events: \code{\link{csc}} with the same \code{baseline} (one
#'     parametric model per cause), or \code{\link{directcif}};
#'   \item part of the population will never have the event: \code{\link{cure}}.
#' }
#' @param formula \code{Event(time, status) ~ covariates} with status 0/1;
#'   \code{Event(time, status, entry = entry)} for delayed entry (left truncation);
#'   \code{Interval(left, right) ~ covariates} for interval-censored times (see the section
#'   Interval-censored data); \code{+ frailty(id)} for a shared gamma frailty of the clusters
#'   \code{id} (see \code{\link{frailty}}). Covariates as in \code{\link[stats]{lm}}. Also allowed:
#'   \code{+ strata(g)}, a separate baseline for every level of \code{g} (see Details);
#'   \code{+ cluster(id)}, a robust variance with scores summed within the clusters \code{id};
#'   \code{+ offset(o)}, a known term added to the linear predictor with coefficient 1 (on the log
#'   hazard scale for PH models, on the log time scale for AFT models).
#' @param data a data frame. Rows with missing values in the variables of the formula are removed.
#' @param baseline the distribution:
#'   \tabular{lll}{
#'   \code{"weibull"} (default) \tab PH or AFT \tab monotone hazard (rising, falling or constant) \cr
#'   \code{"exponential"} \tab PH or AFT \tab constant hazard \cr
#'   \code{"gompertz"} \tab PH \tab hazard rising or falling exponentially (ageing, mortality) \cr
#'   \code{"lognormal"} \tab AFT \tab hazard rising then falling \cr
#'   \code{"loglogistic"} \tab AFT \tab hazard rising then falling, closed forms \cr
#'   \code{"gengamma"} \tab AFT \tab generalized gamma: contains Weibull, log-normal and gamma \cr
#'   \code{"rp"} \tab PH \tab Royston-Parmar spline: any smooth shape, set by \code{df} \cr
#'   \code{"pwexp"} \tab PH \tab piecewise constant hazard, cut at \code{cuts} \cr
#'   }
#'   Compare candidates with \code{AIC()} and with \code{\link{hazard_plot}} against the
#'   non-parametric hazard.
#' @param scale \code{"PH"} or \code{"AFT"}. Default \code{"PH"} where it exists (exponential,
#'   Weibull, Gompertz, spline, piecewise exponential), else \code{"AFT"}. For the Weibull and
#'   exponential the two are the same model with different coefficients (\eqn{\beta_{PH} =
#'   -\beta_{AFT}/\sigma}).
#' @param df spline baseline: degrees of freedom, the number of internal knots plus one (default 3, at most 10000;
#'   \code{df = 1} is the Weibull model). Internal knots are placed at equally spaced quantiles of the
#'   log event times. Values from 2 to 5 are usually enough; compare them with \code{AIC()}.
#' @param knots spline baseline: internal knots on the time scale, instead of \code{df}. They must
#'   lie strictly between the smallest and the largest event time.
#' @param cuts piecewise exponential baseline: cut points of the time axis (default the quartiles
#'   of the event times).
#' @param anc covariates of the shape parameters: a named list of one-sided formulas, for example
#'   \code{list(shape = ~ treat)} (Weibull). The names are the natural names of the shape parameters of
#'   the model: \code{shape} (Weibull, Gompertz, log-logistic),
#'   \code{scale} (\eqn{\sigma} of the log-normal and of the AFT Weibull), \code{scale} and \code{Q}
#'   (generalized gamma), \code{gamma1}, \code{gamma2}, ... (spline), \code{interval2}, \code{interval3}, ...
#'   (piecewise exponential). The exponential model has no shape parameter. Default \code{NULL}: the shape
#'   parameters do not depend on covariates. See Details.
#' @param weights optional case weights, one non-negative number per row of \code{data} (for example
#'   frequency or inverse probability weights). With weights that are not frequencies, use
#'   \code{robust = TRUE}.
#' @param robust \code{TRUE} for the robust (sandwich) variance of Lin and Wei (1989), with every row its
#'   own cluster. Default \code{FALSE}; set to \code{TRUE} automatically when the formula has
#'   \code{cluster()}.
#' @param init optional starting values for difficult fits, in the order intercept, covariates,
#'   stratum terms, shape parameters, covariates of the shape parameters.
#' @param max_iter maximum number of Newton-Raphson iterations (default 200).
#' @param tol convergence tolerance on the relative change of the log-likelihood (one number in (0, 1)).
#' @details
#' Parametrisations, with \eqn{\eta = \beta_0 + z'\beta}:
#' \describe{
#'   \item{PH}{\eqn{H(t \mid z) = e^{\eta} H_0(t)} with \eqn{H_0(t) = t} (exponential),
#'     \eqn{t^{\kappa}} (Weibull; coefficient \code{log(shape)} \eqn{= \log\kappa}) or
#'     \eqn{(e^{a t} - 1)/a} (Gompertz; coefficient \code{shape} \eqn{= a}, any sign; \eqn{a < 0}
#'     gives a fraction that never fails). \eqn{e^{\beta_j}} is a hazard ratio. These are the
#'     \code{"exp"}, \code{"weibullPH"} and \code{"gompertz"} models of \pkg{flexsurv}.}
#'   \item{AFT}{\eqn{\log T = \eta + \sigma W}, coefficient \code{log(scale)} \eqn{= \log\sigma},
#'     with \eqn{W} standard minimum extreme value (Weibull; exponential with \eqn{\sigma = 1}),
#'     standard normal (log-normal) or standard logistic (log-logistic). \eqn{e^{\beta_j}} is a time
#'     ratio (acceleration factor). These are the models of \code{survival::survreg}.}
#'   \item{generalized gamma (\code{"gengamma"})}{AFT, \eqn{\log T = \eta + \sigma W} where, for
#'     \eqn{Q \ne 0}, \eqn{Q^{-2} e^{Q W}} has a gamma distribution with shape \eqn{Q^{-2}} (the
#'     parametrisation of Prentice 1974 and of \pkg{flexsurv}); coefficients \code{log(scale)}
#'     \eqn{= \log\sigma} and \code{Q}. It contains the log-normal (\eqn{Q = 0}), Weibull
#'     (\eqn{Q = 1}) and gamma (\eqn{Q = \sigma}) distributions, so a Wald or likelihood ratio test of
#'     \eqn{Q} chooses between them (Cox et al. 2007). The log density is evaluated in a form that is
#'     free of cancellation near \eqn{Q = 0}; the survivor function uses the incomplete gamma function
#'     for \eqn{|Q| \ge 0.01} and numerical integration of the density for smaller \eqn{|Q|}, so the
#'     likelihood is smooth across the log-normal limit. Derivatives in \eqn{(\mu, \log\sigma, Q)}
#'     are analytic; those of the survival function in \eqn{Q} are integrals over the tail
#'     of the density.}
#'   \item{spline (\code{"rp"})}{\eqn{\log H(t \mid z) = s(\log t) + z'\beta} with a restricted
#'     cubic spline \eqn{s(x) = \gamma_0 + \gamma_1 x + \sum_j \gamma_{j+1} v_j(x)}, linear beyond
#'     the boundary knots at the smallest and largest log event time (Royston and Parmar 2002); the
#'     basis of \code{flexsurv::flexsurvspline}. \code{(Intercept)} is \eqn{\gamma_0}; the
#'     coefficients \code{gamma1}, \code{gamma2}, ... are the shape parameters; \eqn{e^{\beta_j}} is a
#'     hazard ratio. With \code{df = 1} it is the Weibull model.}
#'   \item{piecewise exponential (\code{"pwexp"})}{hazard \eqn{e^{\eta + a_j}} on the interval
#'     \eqn{(c_{j-1}, c_j]}, \eqn{a_1 = 0} (Friedman 1982); the coefficients \code{log rate ratio}
#'     compare each later interval with the first. The maximum likelihood estimates equal those of a
#'     Poisson regression of the events on the split follow-up time.}
#' }
#' The log-likelihood is \eqn{\sum_i d_i \log h(t_i) + \log S(t_i) - \log S(e_i)} with entry time
#' \eqn{e_i} (zero without delayed entry). Gradient and Hessian are analytic and the maximum is found
#' by Newton-Raphson with step halving (and a Levenberg-Marquardt ridge where the information is not
#' positive definite), starting from the exponential fit. Standard errors are from the observed
#' information.
#'
#' \strong{Covariates of the shape parameters, strata, weights, clusters and offset.} With
#' \code{anc = list(shape = ~ v)} the shape parameter (on its scale of estimation, for example
#' \eqn{\log\kappa}) is \eqn{\alpha_0 + v'\alpha}; the coefficients are named \code{log(shape):v}. This is
#' the model of \pkg{flexsurv} with \code{anc} (Jackson 2016). For the spline model,
#' \code{anc = list(gamma1 = ~ v)} is a time-varying effect \eqn{v \log t} on the log cumulative hazard,
#' the \code{tvc} model of Royston and Parmar (2002). \code{strata(g)} gives every level of \code{g}
#' its own baseline: indicator terms of the levels after the first (reference) enter the linear
#' predictor and every shape parameter (for the exponential model, the linear predictor only); the
#' covariate effects are common to the strata. Their estimates are printed in a separate table. With
#' \code{weights}, every subject contributes \eqn{w_i} times its log-likelihood. With \code{robust = TRUE}
#' or \code{cluster()}, the variance is \eqn{A^{-1} B A^{-1}}, with \eqn{A} the observed information and
#' \eqn{B} the sum over clusters of the outer products of the summed score contributions (Lin and Wei 1989;
#' Therneau and Grambsch 2000, sec. 7.2); the model-based variance is kept in the slot \code{vcov_model}.
#' Under a robust variance the likelihood ratio test against the null model is not printed, because it
#' does not use the robust variance; the Wald tests of the table do. The null model of that test keeps
#' the strata, the shape covariates, the offset and the weights.
#'
#' \code{print()} shows the effects on the ratio scale with a one-line reading of every effect with
#' \eqn{p < 0.05}; \code{summary()} adds the baseline distribution on its natural scale (rate or time
#' scale, shape) and notes on interpretation.
#'
#' Estimation is by maximum likelihood with analytic first and second derivatives (central
#' differences for the generalized gamma), by Newton-Raphson with step halving. Standard errors are
#' the inverse of the observed information. With delayed entry, each subject contributes
#' \eqn{\log f(t)} or \eqn{\log S(t)} minus \eqn{\log S(entry)} (Klein and Moeschberger 2003,
#' Section 3.4).
#' @section Interpreting the coefficients:
#' \describe{
#'   \item{PH models}{\eqn{e^\beta} is a \strong{hazard ratio}, read as in \code{\link{cox}}: HR 0.70
#'     means a 30\% lower event rate at every time.}
#'   \item{AFT models}{\eqn{e^\beta} is a \strong{time ratio} (acceleration factor): TR 1.40 means
#'     that the time to the event is stretched by 40\% (every quantile of survival time, the median
#'     included, is 1.4 times longer); TR < 1 means shorter times and worse prognosis. Note the
#'     opposite direction to the HR: a protective factor has HR < 1 but TR > 1.}
#'   \item{Shape parameters}{(\code{log(shape)}, \code{log(scale)}, \code{Q}, \code{gamma1}, ...)
#'     describe the baseline and are rarely interpreted on their own. For the Weibull, a shape
#'     \eqn{\kappa > 1} means a rising hazard; for the generalized gamma, \eqn{Q} near 1 means that
#'     the Weibull fits, near 0 the log-normal.}
#' }
#' Absolute quantities usually speak more clearly than coefficients:
#' \code{predict(fit, newdata, times)} (survival), \code{type = "quantile", p = 0.5} (median time),
#' \code{type = "rmst"} (restricted mean). A sentence for a report: \emph{"In a Weibull
#' accelerated failure time model, treatment prolonged the time to progression by 40\% (time ratio
#' 1.40, 95\% CI 1.15 to 1.70); predicted median 14.2 versus 10.1 months."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{The distribution fits}{compare the fitted hazard and cumulative hazard with the
#'     non-parametric estimates: \code{hazard_plot(fit)}; \code{\link{dist_plot}} draws the
#'     linearising plots of each distribution (for example \eqn{\log H} against \eqn{\log t}, a straight
#'     line for the Weibull); compare candidate distributions with \code{AIC()}.}
#'   \item{PH or AFT structure}{for PH models, \code{\link{ph_test}} on a \code{cox} fit with the
#'     same covariates checks proportional hazards.}
#'   \item{Extrapolation}{beyond follow-up, the curve depends on the distribution only; compare the
#'     extrapolations of several well-fitting distributions before relying on one.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{WARNING: the fit did NOT converge}}{often a distribution that cannot describe the
#'     data (the generalized gamma on small samples), separation, or interval-censored data that are
#'     almost all left-censored. Try another baseline or give \code{init}. The scale of a covariate
#'     and the unit of time are not a cause.}
#'   \item{\code{reason: a parameter is diverging or drifts on a flat likelihood}}{a coefficient or
#'     a shape parameter has no finite estimate, or the data say almost nothing about it (for example
#'     interval-censored times whose intervals are all very wide); its standard error is not meaningful. The print then has the line \code{NOTE: the search ended, but an estimate is
#'     not reliable}.}
#'   \item{\code{the spline model needs at least two distinct event times}}{too few events for
#'     \code{"rp"}.}
#'   \item{\code{internal knots must lie strictly between the smallest and the largest event time}}{
#'     choose \code{knots} inside the range of the event times, or a smaller \code{df}.}
#'   \item{\code{parsurv() is for one event (status 0/1)}}{use \code{csc(..., baseline = )} for
#'     competing risks.}
#'   \item{\code{anc: '...' is not a shape parameter of the ... model; use ...}}{the names of \code{anc}
#'     are the shape parameters listed under \code{anc}; the message names those of the model fitted.}
#'   \item{\code{anc: the ... model has no shape parameter}}{the exponential model; use the Weibull.}
#'   \item{\code{anc: the formula of '...' may contain ordinary covariates only}}{\code{strata()},
#'     \code{cluster()}, \code{tt()} and \code{frailty()} belong in the main formula.}
#'   \item{\code{anc: the covariates of '...' have missing or non-finite values}}{rows used by the
#'     model must have every covariate of \code{anc}; remove or correct them.}
#'   \item{\code{a linear combination of the other covariates of the shape parameter '...'}}{the model
#'     is refused, naming the column; remove it from the formula of \code{anc} (the same check as for
#'     the main covariates).}
#'   \item{\code{weights must be finite and non-negative} (or numeric, or one per row)}{check the
#'     vector given to \code{weights}.}
#'   \item{\code{frailty() cannot be combined with robust = TRUE in parsurv()}}{the frailty is itself the model of the
#'     dependence within clusters; use \code{frailty()} alone or \code{cluster()} with the robust variance. Weights,
#'     \code{anc}, \code{strata()} and \code{offset()} are available with \code{frailty()} (see \code{\link{frailty}}).}
#'   \item{\code{init must have ... values}}{give one starting value per parameter, in the order of
#'     \code{init}.}
#'   \item{\code{newdata does not have the variable(s) of anc}}{\code{predict()} needs the covariates of
#'     the shape parameters and the stratum variables as well.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC},
#'     \code{BIC}, \code{nobs}, \code{predict} (types \code{"survival"}, \code{"hazard"}, \code{"cumhaz"},
#'     \code{"quantile"}, \code{"rmst"}, \code{"mean"}), \code{residuals}, \code{\link{estimates}}, \code{as.data.frame}, \code{plot},
#'     \code{formula}, \code{model.matrix}, \code{update}, \code{anova} (nested parametric models).}
#'   \item{Checks of the model}{\code{\link{dist_plot}} (fit of the distribution), \code{\link{hazard_plot}} (fitted against
#'     nonparametric hazard), \code{residuals(fit, type = "coxsnell")}.}
#'   \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}} (also with strata, shape
#'     covariates, offset and the case weights of the fit).}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}, \code{\link{compare_models}}.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{\link{cif_data}} (one event type), \code{\link{ph_test}} and
#'     \code{\link{time_effects}} (Cox models only; the shape of the hazard is part of the parametric model).}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}; 82 data sets): AFT models agree with \code{survival::survreg} to \eqn{3 \times
#' 10^{-9}} for coefficients, \eqn{2 \times 10^{-10}} for standard errors and \eqn{3 \times 10^{-11}} for
#' the log-likelihood; all distributions agree with \code{flexsurv::flexsurvreg} and
#' \code{flexsurvspline} within the tolerance of their optimisers (log-likelihood to a relative
#' \eqn{10^{-7}}, covariate coefficients and standard errors to about \eqn{10^{-4}}), and where they
#' differ more, SurvX reaches the higher log-likelihood. In a Monte Carlo study (1000 replications,
#' \eqn{n} = 200 to 1000, with and without delayed entry) the 95\% intervals covered 92.9 to 96.3\%.
#' On \eqn{n = 10000}, a Weibull fit takes about 0.02 s (\code{flexsurvreg}: 0.17 s), a
#' generalized gamma fit 0.36 s (2.8 s) and a spline fit 0.03 s (\code{flexsurvspline}: 1.6 s).
#' With weights, \code{offset()} and \code{cluster()}, coefficients agree with \code{survreg} to
#' \eqn{3 \times 10^{-11}} and the robust variance to \eqn{2 \times 10^{-13}}; replicated rows give the same fit as
#' whole-number weights; with \code{strata()} and \code{anc} the log-likelihood equals that of
#' \code{flexsurvreg}. The spline model with \code{anc = list(gamma1 = ~ v)} agrees with
#' \code{rstpm2::stpm2} (\code{tvc}) and \code{flexsurvspline} to \eqn{3 \times 10^{-8}} in the
#' log-likelihood, \eqn{2 \times 10^{-7}} in the coefficients and \eqn{2 \times 10^{-7}} in survival
#' (\eqn{n} = 600 and 3000), and is 10 to 20 times faster than \code{stpm2}.
#' Restricted means (\code{type = "rmst"}) agree with the closed form of the Weibull model to a relative \eqn{10^{-13}}{1e-13}
#' (shapes 0.05 to 12) and with \code{stats::integrate} to \eqn{10^{-13}}{1e-13} for fitted models of the other families.
#' @section Interval-censored data:
#' With \code{\link{Interval}(left, right)} on the left-hand side, every subject contributes
#' \eqn{S(L) - S(R)} (an event between two visits), \eqn{1 - S(R)} (left censoring), \eqn{S(L)}
#' (right censoring) or the density (an exact time) to the likelihood, for every family, with exact
#' first and second derivatives (Lindsey and Ryan 1998; Sun 2006). The fit starts from the fit to the
#' midpoints of the intervals, which is a starting value only. This is the parametric counterpart of
#' \code{\link[survival]{survreg}} with \code{Surv(left, right, type = "interval2")} (and covers
#' also the Gompertz, generalized gamma, Royston-Parmar and piecewise exponential models).
#' \code{print()}, \code{predict()}, \code{AIC()}, \code{estimates()} work as usual; \code{plot()}
#' and \code{\link{hazard_plot}} (survival or cumulative hazard) draw the Turnbull estimate
#' (\code{\link{turnbull}}) as the non-parametric reference. Residuals are not defined for these data.
#' Delayed entry cannot be combined with interval censoring.
#' @return
#' An S7 object of class \code{ParSurvFit}. Main slots: \code{coefficients}, \code{vcov},
#' \code{loglik}, \code{baseline}, \code{scale}, \code{n}, \code{nevent}, \code{converged}, and the
#' knots or cut points of the spline and piecewise baselines; with modifiers also \code{weights},
#' \code{offset}, \code{cluster}, \code{robust}, \code{vcov_model} (model-based variance),
#' \code{strata}, \code{strata_levels} and \code{anc}.
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(fit)}, \code{summary(fit)} \tab HRs or time ratios with intervals and p-values,
#'     shape parameters, \code{Reading:} lines \cr
#'   \code{\link{estimates}(fit)} \tab the table as a data frame \cr
#'   \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}
#'     \tab extractors (\code{AIC(fit1, fit2)} compares distributions) \cr
#'   \code{predict(fit, newdata, times, type)} \tab \code{"survival"}, \code{"hazard"},
#'     \code{"cumhaz"}, \code{"quantile"} (at probabilities \code{p}), \code{"rmst"}; \code{se = TRUE}
#'     adds delta-method standard errors and limits (see \code{\link{predict.SurvX}}) \cr
#'   \code{plot(fit)}, \code{\link{hazard_plot}} \tab fitted survival, hazard or cumulative hazard,
#'     with the non-parametric estimate for comparison \cr
#'   \code{residuals(fit, type)} \tab Cox-Snell, martingale and deviance residuals \cr
#' }
#' @references
#' \emph{Parametric models (general):}
#' Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed.
#'   Wiley, Chapters 2-3.
#' Lawless JF (2003). Statistical Models and Methods for Lifetime Data, 2nd ed. Wiley, Chapters 4-6.
#' Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data,
#'   2nd ed. Springer, Sections 3.4 (delayed entry), 3.5 and 12.
#'
#' \emph{Spline (Royston-Parmar) model:}
#' Royston P, Parmar MKB (2002). Flexible parametric proportional-hazards and proportional-odds
#'   models for censored survival data, with application to prognostic modelling and estimation of
#'   treatment effects. Statistics in Medicine 21:2175-2197.
#'
#' \emph{Piecewise exponential model:}
#' Friedman M (1982). Piecewise exponential models for survival data with covariates. Annals of
#'   Statistics 10:101-113.
#'
#' \emph{Generalized gamma:}
#' Prentice RL (1974). A log gamma model and its maximum likelihood estimation. Biometrika
#'   61:539-544.
#' Cox C, Chu H, Schneider MF, Munoz A (2007). Parametric survival analysis and taxonomy of hazard
#'   functions for the generalized gamma distribution. Statistics in Medicine 26:4352-4374.
#'
#' \emph{Shape covariates, robust variance, mean survival time:}
#' Jackson C (2016). flexsurv: a platform for parametric survival modeling in R. Journal of
#'   Statistical Software 70(8).
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of
#'   the American Statistical Association 84:1074-1078.
#' Collett D (2015). Modelling Survival Data in Medical Research, 3rd ed. Chapman and Hall/CRC.
#'
#' \emph{Model comparison:}
#' Akaike H (1974). A new look at the statistical model identification. IEEE Transactions on
#'   Automatic Control 19:716-723.
#'
#' All references: \code{sx_references("parsurv")}.
#' @seealso
#' \code{\link{Interval}}, \code{\link{turnbull}} for interval-censored data;
#' \code{\link{cox}}; \code{\link{csc}} with a parametric \code{baseline} for competing risks;
#' \code{\link{cure}}; \code{\link{hazard_plot}}, \code{\link{hazard_np}} and \code{\link{dist_plot}}
#' to check the fit; \code{\link{predict.SurvX}}.
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(treat = rbinom(n, 1, 0.5), age = round(rnorm(n, 60, 10)))
#' t <- rweibull(n, shape = 1.5, scale = 4 * exp(0.4 * d$treat - 0.02 * (d$age - 60)))
#' cens <- runif(n, 0, 8)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#'
#' ## 1. Weibull PH: hazard ratios
#' fit <- parsurv(Event(time, status) ~ treat + age, d)
#' fit
#'
#' ## 2. the same model as AFT: time ratios
#' parsurv(Event(time, status) ~ treat + age, d, scale = "AFT")
#'
#' ## 3. choosing the distribution
#' AIC(fit,
#'     parsurv(Event(time, status) ~ treat + age, d, baseline = "lognormal"),
#'     parsurv(Event(time, status) ~ treat + age, d, baseline = "rp", df = 3))
#' hazard_plot(fit)                       # fitted against non-parametric hazard
#'
#' ## 4. absolute predictions for two patients aged 60
#' nd <- data.frame(treat = 0:1, age = 60)
#' predict(fit, nd, times = c(2, 5), se = TRUE)$est        # survival
#' predict(fit, nd, type = "quantile", p = 0.5)            # median time
#' predict(fit, nd, times = 5, type = "rmst")              # restricted mean up to 5
#'
#' ## 5. generalized gamma: Q near 1 supports the Weibull
#' summary(parsurv(Event(time, status) ~ treat + age, d, baseline = "gengamma"))
#'
#' ## 6. shape depending on treatment, a baseline per centre, clustered robust variance
#' d$centre <- rep(c("A", "B", "C"), 100); d$id <- rep(1:100, 3)
#' fm <- parsurv(Event(time, status) ~ treat + age + strata(centre) + cluster(id), d,
#'               anc = list(shape = ~ treat))
#' fm
#' predict(fm, data.frame(treat = 0:1, age = 60, centre = "A"), type = "mean")  # mean time
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
parsurv <- function(formula, data, baseline = "weibull", scale = NULL, df = 3L, knots = NULL, cuts = NULL, anc = NULL,
                    weights = NULL, robust = FALSE, init = NULL, max_iter = 200L, tol = 1e-10) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  dist <- .par_dist(baseline)
  scale <- .par_scale(dist, scale)
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) stop("robust must be TRUE or FALSE", call. = FALSE)
  if (missing(data) || is.null(data)) data <- environment(formula)
  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "parsurv()", interval_ok = TRUE, frailty_ok = TRUE, specials_ok = TRUE,
                 offset_ok = TRUE)
  if (!is.null(f$frailty)) {
    if (robust)
      stop("frailty() cannot be combined with robust = TRUE in parsurv(): the frailty is itself the model of the dependence ",
           "within clusters; use frailty() alone or cluster() with the robust variance", call. = FALSE)
    return(.par_frailty(cl, f, data, dist, scale, init, max_iter, tol, df, knots, cuts, anc, weights))
  }
  if (!is.null(f$time2)) {
    if (any(f$status > 1L))
      stop("parsurv() is for one event; for interval-censored competing risks use directcif()", call. = FALSE)
    return(.parsurv_ic(cl, f, data, dist, scale, init, max_iter, tol, df, knots, cuts, anc, weights, robust))
  }
  if (any(f$status > 1L))
    stop("parsurv() is for one event (status 0/1); for competing risks use csc(..., baseline = \"", dist, "\")", call. = FALSE)
  if (any(f$time <= 0)) stop("times must be positive for parametric models", call. = FALSE)
  kn <- .par_knots(dist, f$time, f$status, df, knots, cuts)
  mods <- .par_mods(f, data, anc, weights, robust, dist, scale, kn)
  r <- .par_fit2(f$time, f$status, f$X, dist, scale, kn, f$entry, NULL, mods, init, max_iter, tol)
  # the model without covariates (strata, shape covariates, offset and weights kept) for the likelihood ratio test
  m0 <- mods; m0$robust <- FALSE
  ln <- if (ncol(f$X)) tryCatch(.par_fit2(f$time, f$status, f$X[, 0L, drop = FALSE], dist, scale, kn, f$entry, NULL, m0, NULL,
                                          max_iter, tol)$loglik, error = function(e) NA_real_) else r$loglik
  .par_object(cl, f, r, mods, dist, scale, kn, ln, f$time, f$status)
}

.par_fit_ic <- function(L, R, type, X, dist, scale, init, max_iter, tol, knots) {
  n <- length(L); p <- ncol(X)
  P <- 1L + p + .nshape(dist, knots)
  r <- .C("SX_par_fit_ic", as.integer(n), as.integer(p), .par_dists[[dist]], as.integer(scale == "AFT"),
          as.integer(length(knots)), if (length(knots)) as.double(knots) else double(1),
          as.double(L), as.double(R), as.integer(type), .rm(X), as.integer(!is.null(init)),
          if (is.null(init)) double(P) else as.double(init), as.integer(max_iter), as.double(tol),
          theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "parametric fit (interval-censored)")
  nm <- c("(Intercept)", colnames(X), .shape_name(dist, scale, knots))
  V <- matrix(r$var, P, P, byrow = TRUE, dimnames = list(nm, nm))
  ok <- all(is.finite(r$theta)) && all(is.finite(diag(V))) && all(diag(V) >= 0) && is.finite(r$info_d[2L])
  list(theta = stats::setNames(r$theta, nm), var = V,
       loglik = r$info_d[2L], iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]) && ok,
       flags = r$info_i[3L], nevent = r$info_i[4L])
}

# interval-censored parametric fit: the likelihood is maximised from the fit to the midpoints of the
# intervals (a start only; the estimates are those of the interval-censored likelihood)
.parsurv_ic <- function(cl, f, data, dist, scale, init, max_iter, tol, df, knots, cuts, anc = NULL, weights = NULL, robust = FALSE) {
  L <- f$time; R <- f$time2
  type <- .ic_type(L, R)
  if (!any(type > 0L)) stop("no events: every subject is right-censored", call. = FALSE)
  mid <- .ic_mid(L, R)
  ev <- as.integer(type > 0L)
  kn <- .par_knots(dist, mid, ev, df, knots, cuts)
  mods <- .par_mods(f, data, anc, weights, robust, dist, scale, kn)
  m0 <- mods; m0$robust <- FALSE                       # starts and the model without covariates: no sandwich needed
  start_of <- function(X, given) {
    if (!is.null(given)) return(as.double(given))
    # a start only: a looser tolerance saves the last Newton steps; the estimates are those of the
    # interval-censored fit below, which uses the requested tolerance
    s0 <- tryCatch(.par_fit2(mid, ev, X, dist, scale, kn, NULL, NULL, m0, NULL, max_iter, max(tol, 1e-6)), error = function(e) NULL)
    if (is.null(s0) || !all(is.finite(s0$theta)))
      stop("no starting values: the model could not be fitted to the midpoints of the intervals; give init", call. = FALSE)
    unname(s0$theta)
  }
  # The model without covariates is fitted first (its log-likelihood is reported), from the
  # closed-form start of the C++ core (exponential rate on the midpoints); unless init is given, its
  # estimates with all coefficients 0 start the full model. Whenever a fit does not converge from such
  # a start, it is repeated from the fit to the midpoints of the intervals (the former start). The
  # estimates are those of the interval-censored likelihood either way.
  X0 <- f$X[, 0L, drop = FALSE]
  p <- ncol(f$X)
  fit <- function(X, st, md = mods) tryCatch(.par_fit2(L, type, X, dist, scale, kn, NULL, R, md, st, max_iter, tol),
                                             error = function(e) NULL)
  ok <- function(r) !is.null(r) && isTRUE(r$converged)
  r0 <- NULL
  if (p) {
    r0 <- fit(X0, NULL, m0)
    if (!ok(r0)) { r0b <- tryCatch(fit(X0, start_of(X0, NULL), m0), error = function(e) NULL); if (!is.null(r0b)) r0 <- r0b }
  }
  r <- if (!is.null(init)) fit(f$X, as.double(init))
       else if (!p) fit(f$X, NULL)
       else if (ok(r0)) fit(f$X, unname(c(r0$theta[1L], rep(0, p), r0$theta[-1L])))
       else NULL
  if (is.null(r) || (is.null(init) && !ok(r)))
    r <- .par_fit2(L, type, f$X, dist, scale, kn, NULL, R, mods, start_of(f$X, init), max_iter, tol)
  ln <- if (p) (if (is.null(r0)) NA_real_ else r0$loglik) else r$loglik
  .par_object(cl, f, r, mods, dist, scale, kn, ln, ifelse(is.finite(R), R, L), ev, interval = list(left = L, right = R, type = type))
}

# parametric cause-specific hazards: one fit of sc_par_fit2 per cause, with the shared offset of the formula plus the offset of
# that cause (cause_offset; ADR-026 addendum), the strata as indicator terms in the linear predictor and in every shape parameter
# of the cause (as parsurv()), and the robust variance over the clusters (Lin & Wei 1989) with cluster() or robust = TRUE.
# co: list(values, formulas) of .sx_cause_offsets(), or NULL.
.pcsc <- function(cl, f, baseline, scale, max_iter, tol, df = 3L, knots = NULL, cuts = NULL, kn_list = NULL, co = NULL,
                  robust = FALSE) {
  K <- max(f$status)
  if (any(f$time <= 0)) stop("times must be positive for parametric models", call. = FALSE)
  for (a in c("baseline", "scale")) if (!length(get(a)) %in% c(if (a == "scale") 0L, 1L, K))
    stop(a, " must have one value, or one for each of the ", K, " causes of the data (it has ", length(get(a)), ")", call. = FALSE)
  if (is.list(knots) || is.list(cuts)) stop(if (is.list(knots)) "knots" else "cuts", " must be a vector of times, the same for every cause", call. = FALSE)
  dist <- rep_len(vapply(baseline, .par_dist, character(1)), K)
  sc <- rep_len(if (is.null(scale)) NA_character_ else scale, K)
  sc <- vapply(seq_len(K), function(k) .par_scale(dist[k], sc[k]), character(1))
  S <- if (length(f$strata_levels) > 1L) .par_strata_cols(f$strata, f$strata_levels, f$strata_vars) else NULL
  clc <- if (is.null(f$cluster)) NULL else as.integer(factor(f$cluster)) - 1L
  rob <- isTRUE(robust) || !is.null(clc)
  models <- lapply(seq_len(K), function(k) .sx_of_cause(k, {
      st <- .sx_cause_events(f$status, k)
      kn <- if (is.null(kn_list)) .par_knots(dist[k], f$time, st, df, knots, cuts) else kn_list[[k]]
      lay <- .par_vlayout(dist[k], kn, NULL, NULL, S)
      mods <- list(w = NULL, off = .off_total(f$offset, co$values[[k]]), S = S, V = lay$V, vuse = lay$vuse, cl = clc,
                   ncl = if (is.null(clc)) 0L else max(clc) + 1L, robust = rob, anc = NULL)
      r <- .par_fit2(f$time, st, f$X, dist[k], sc[k], kn, f$entry, NULL, mods, NULL, max_iter, tol)
      # the model without covariates (strata and offset kept) for the likelihood ratio test
      m0 <- mods; m0$robust <- FALSE
      ln <- if (ncol(f$X)) tryCatch(.par_fit2(f$time, st, f$X[, 0L, drop = FALSE], dist[k], sc[k], kn, f$entry, NULL, m0, NULL,
                                              max_iter, tol)$loglik, error = function(e) NA_real_) else r$loglik
      m <- .par_object(cl, f, r, mods, dist[k], sc[k], kn, ln, f$time, st)
      m@event_label <- paste("cause", k)
      # the offset of this model is shared + cause k; only the shared part has terms of the formula
      if (!is.null(co$values[[k]])) m@offset_terms <- c(f$offset_terms, paste0("cause_offset[[\"", k, "\"]]"))
      m
  }))
  names(models) <- paste0("cause", seq_len(K))
  ParCSCFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, models = models,
            K = as.integer(K), dist = unname(dist), scale = unname(sc), n = length(f$time), time = f$time,
            status = f$status, entry = f$entry, X = f$X, offset = f$offset, offset_terms = f$offset_terms,
            cause_offset = co$values, cause_offset_formulas = co$formulas, strata = f$strata, strata_levels = f$strata_levels,
            strata_vars = f$strata_vars, cluster = f$cluster, robust = rob)
}

# the offsets of the K causes of a parametric csc fit for rows of newdata (NULL: the fitted rows); NULL when the fit has none
.parcsc_offs <- function(object, newdata = NULL) {
  if (!.csc_has_offset(object)) return(NULL)
  lapply(seq_len(object@K), function(k) .csc_offset(object, k, newdata))
}

# Designs of a parametric csc fit, list(X = covariates, S = stratum indicators or NULL, offs = offsets of the K causes or NULL):
# for rows of newdata (NULL: the fitted rows; P1: strata and offset variables must be in newdata), for the typical profile (one
# row per stratum, offsets at their sample means), and rows i of a design. Layout only.
.parcsc_S <- function(object, codes) {
  if (.par_nstrata_cols(object) > 0L) .par_strata_cols(codes, object@strata_levels, object@strata_vars) else NULL
}
.parcsc_design <- function(object, newdata = NULL) {
  list(X = .sx_some_rows(.sx_newX(object, newdata)), S = .parcsc_S(object, .sx_newstrata(object, newdata)), offs = .parcsc_offs(object, newdata))
}
.parcsc_profile <- function(m) {
  pf <- .profile(m); L <- .par_nstrata_cols(m) + 1L
  offs <- .parcsc_offs(m)
  if (!is.null(offs)) offs <- lapply(offs, function(o) if (is.null(o)) NULL else rep(.off_mean(o), L))
  list(X = pf$X[rep(1L, L), , drop = FALSE], S = .parcsc_S(m, seq_len(L) - 1L), offs = offs, desc = pf$label,
       labels = paste0("typical covariate values", if (L > 1L) paste0(", stratum ", m@strata_levels) else "",
                       if (!is.null(offs)) ", offset at its mean" else ""))
}
.parcsc_rows <- function(D, i) {
  list(X = D$X[i, , drop = FALSE], S = if (is.null(D$S)) NULL else D$S[i, , drop = FALSE],
       offs = if (is.null(D[["offs"]])) NULL else lapply(D[["offs"]], function(o) if (is.null(o)) NULL else o[i]))
}
# the design of cause k alone (hazards of one cause) in the layout of .par_predict_D()
.parcsc_cause_D <- function(object, k, D) {
  m <- object@models[[k]]
  lay <- .par_vlayout(m@dist, m@knots, NULL, NULL, D$S)
  list(X = if (is.null(D$S)) D$X else cbind(D$X, D$S), offset = D[["offs"]][[k]], V = lay$V, vuse = lay$vuse)
}

# ----------------------------------------------------------------------------------------------
# prediction
# ----------------------------------------------------------------------------------------------

# pointwise limits: survival-type quantities on the complementary log-log scale, positive ones on the log scale
.pred_limits <- function(est, se, type, level) {
  zq <- .zq(level)
  if (type %in% c("survival", "cif")) {
    lim <- .cif_interval(est, se, zq)
    return(list(lower = array(lim$lower, dim(est), dimnames(est)), upper = array(lim$upper, dim(est), dimnames(est))))
  }
  lim <- .sx_log_limits(est, se, zq)
  lo <- up <- est
  lo[] <- lim$lower; up[] <- lim$upper                 # keep the shape and names of est
  list(lower = lo, upper = up)
}

# predictions of a parametric fit for a design D = list(X (covariates and stratum indicators, no intercept column), offset,
# V, vuse) from .par_design() or .par_profile(); type "mean" ignores at
.par_predict_D <- function(object, D, at, type, se, level, average = FALSE) {
  Xn <- D$X; nn <- nrow(Xn)
  is_mean <- type == "mean"
  nt <- if (is_mean) 1L else length(at)
  usevar <- isTRUE(se) && all(is.finite(object@vcov))
  cells <- if (average) nt else nn * nt
  kn <- object@knots; V <- D$V; nv <- if (is.null(V)) 0L else ncol(V)
  r <- .C("SX_par_predict2", object@dist_code, object@aft, 0L, as.integer(length(kn)), if (length(kn)) as.double(kn) else double(1),
          as.integer(ncol(Xn)), as.integer(nv), if (nv) as.integer(t(D$vuse)) else integer(1), as.double(object@coefficients),
          as.integer(usevar), if (usevar) as.double(object@vcov) else double(1), as.integer(nn), .rm(Xn),
          as.integer(!is.null(D$offset)), if (is.null(D$offset)) double(1) else as.double(D$offset), if (nv) .rm(V) else double(1),
          as.integer(nt), if (is_mean) 0 else as.double(at), .par_types[[type]], as.integer(average),
          out = double(cells), se = double(cells), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "predict")
  cn <- if (is_mean) "mean" else if (type == "quantile") paste0("p=", at) else paste0("t=", at)
  nr <- if (average) 1L else nn
  est <- .matrix_rm(r$out, nr, nt, list(NULL, cn))
  if (!isTRUE(se)) return(est)
  s <- if (usevar) .matrix_rm(r$se, nr, nt, list(NULL, cn)) else est * NA_real_
  lim <- .pred_limits(est, s, type, level)
  list(est = est, se = s, lower = lim$lower, upper = lim$upper)
}

# predictions at covariate rows Xn only: for models without strata, shape covariates and offset (cause-specific parametric
# models, the baseline of a frailty model)
.par_predict_X <- function(object, Xn, at, type, se, level, average = FALSE) {
  if (.par_has_design(object)) stop("internal: this model has strata, shape covariates or an offset; use .par_design()", call. = FALSE)
  .par_predict_D(object, list(X = Xn), at, type, se, level, average)
}

# predictions of parametric fits: documented in man/predict.SurvX.Rd (roxygen block in R/cox.R)
S7::method(predict, ParSurvFit) <- function(object, newdata = NULL, times = NULL,
                                           type = c("survival", "hazard", "cumhaz", "quantile", "rmst", "mean"),
                                           p = 0.5, se = FALSE, level = 0.95, average = FALSE, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "parsurv()", "single")
  type <- match.arg(type)
  if (!is.null(times) && type %in% c("quantile", "mean"))
    stop("times is not used with type = \"", type, "\", which does not depend on time", if (type == "quantile") " (the probability is p)" else "", call. = FALSE)
  if (!missing(p) && type != "quantile") stop("p is used only with type = \"quantile\"", call. = FALSE)
  at <- if (type == "quantile") p else if (type == "mean") NULL else times
  if (type != "mean" && (is.null(at) || !length(at))) stop("times must be given (p for type = \"quantile\")", call. = FALSE)
  if (type == "quantile" && any(!(at > 0 & at < 1))) stop("p must be between 0 and 1", call. = FALSE)
  .par_predict_D(object, .par_design(object, newdata), if (is.null(at)) NULL else as.double(at), type, se, level, average)
}

# CIF of cause k (0: event-free probability) of a parametric cause-specific fit at a design D of .parcsc_design(),
# .parcsc_profile() or .parcsc_rows(); its stratum indicators and offsets are required when the fit has strata or an offset
.parcsc_predict_D <- function(object, D, times, k, se, level, average = FALSE, threads = 2L) {
  if (any(!is.finite(times)) || any(times < 0)) stop("times must be finite and non-negative", call. = FALSE)
  offs <- D[["offs"]]; S <- D$S
  if (.csc_has_offset(object) && is.null(offs)) stop("internal: the offsets of the rows are needed for this model", call. = FALSE)
  if (.par_nstrata_cols(object) > 0L && is.null(S)) stop("internal: the strata of the rows are needed for this model", call. = FALSE)
  Xn <- if (is.null(S)) D$X else cbind(D$X, S)
  # stratum indicators act on every shape parameter of every cause: V = S, vuse = K blocks of nshape_k x nv ones
  nv <- if (is.null(S)) 0L else ncol(S)
  vu <- if (nv) unlist(lapply(object@models, function(m) rep(1L, .nshape(m@dist, m@knots) * nv))) else integer(0)
  o <- order(times); ts <- as.double(times[o])
  K <- object@K; nn <- nrow(Xn); nt <- length(ts)
  th <- unlist(lapply(object@models, function(m) unname(m@coefficients)))
  V <- unlist(lapply(object@models, function(m) as.double(t(m@vcov))))
  usevar <- isTRUE(se) && all(is.finite(V))
  cells <- if (average) nt else nn * nt
  kn <- lapply(object@models, function(m) m@knots)
  # offsets: K x nn, cause by cause (layout; 0 where a cause has none)
  has_off <- !is.null(offs) && any(!vapply(offs, is.null, logical(1)))
  om <- if (has_off) unlist(lapply(seq_len(K), function(j) if (is.null(offs[[j]])) double(nn) else rep_len(as.double(offs[[j]]), nn)))
        else double(1)
  r <- .C("SX_parcsc_predict2", as.integer(K), vapply(object@models, function(m) m@dist_code, integer(1)),
          vapply(object@models, function(m) m@aft, integer(1)), vapply(kn, length, integer(1)),
          if (length(unlist(kn))) as.double(unlist(kn)) else double(1), as.integer(ncol(Xn)), as.integer(nv),
          if (length(vu)) vu else integer(1), as.double(th),
          as.integer(usevar), if (usevar) as.double(V) else double(1), as.integer(k), as.integer(nn), .rm(Xn),
          as.integer(has_off), om, if (nv) .rm(S) else double(1), as.integer(nt), ts, as.double(max(object@time, ts)), as.integer(average),
          out = double(cells), se = double(cells), threads = as.integer(threads), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "predict")
  nr <- if (average) 1L else nn
  back <- order(o); cn <- paste0("t=", times)
  est <- .matrix_rm(r$out, nr, nt)[, back, drop = FALSE]; dimnames(est) <- list(NULL, cn)
  if (!isTRUE(se)) return(est)
  s <- if (usevar) .matrix_rm(r$se, nr, nt)[, back, drop = FALSE] else est * NA_real_
  dimnames(s) <- list(NULL, cn)
  lim <- .pred_limits(est, s, "cif", level)
  list(est = est, se = s, lower = lim$lower, upper = lim$upper)
}

S7::method(predict, ParCSCFit) <- function(object, newdata = NULL, times, cause = 1L, type = c("cif", "survival"),
                                          se = FALSE, level = 0.95, average = FALSE, threads = 2L, ...) {
  .sx_check_args()
  if (missing(times)) stop("predict(): times are needed: the cumulative incidence is predicted at given times", call. = FALSE)
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a parametric csc() fit", NULL)
  .check_threads(threads)
  type <- match.arg(type)
  k <- if (type == "survival") 0L else as.integer(cause)
  if (k > object@K) stop("cause ", k, " does not occur in the data", call. = FALSE)
  # P1: with strata or an offset, their variables must be in newdata (an error otherwise, never a silent 0)
  .parcsc_predict_D(object, .parcsc_design(object, newdata), times, k, se, level, average, threads)
}

# ----------------------------------------------------------------------------------------------
# extractors of the parametric cause-specific fit
# ----------------------------------------------------------------------------------------------
S7::method(coef, ParCSCFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "coef()")
  lapply(object@models, function(m) m@coefficients)
}
S7::method(vcov, ParCSCFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "vcov()")
  lapply(object@models, function(m) m@vcov)
}
S7::method(nobs, ParCSCFit) <- function(object, ...) object@n
S7::method(logLik, ParCSCFit) <- function(object, ...) {
  structure(.sx_reduce("sum", vapply(object@models, function(m) m@loglik, numeric(1))),
            df = sum(vapply(object@models, function(m) length(m@coefficients), integer(1))), nobs = object@n, class = "logLik")
}
S7::method(confint, ParCSCFit) <- function(object, parm, level = 0.95, ...) {
  .sx_method_cause(list(...), object, "confint()")
  chosen <- !missing(parm)
  lapply(object@models, function(m) {
    out <- confint(m, level = level)
    if (chosen) .sx_parm_rows(out, parm) else out
  })
}
S7::method(formula, ParCSCFit) <- function(x, ...) stats::formula(x@terms)
S7::method(getCall, ParCSCFit) <- function(x, ...) x@model_call
S7::method(terms, ParCSCFit) <- function(x, ...) x@terms
S7::method(model.matrix, ParCSCFit) <- function(object, ...) object@X

.par_estimates <- function(m, cause, level) {
  est <- m@coefficients; nm <- names(est); p <- ncol(m@X)
  nS <- .par_nstrata_cols(m); ns <- .nshape(m@dist, m@knots)
  role <- c("baseline", rep("beta", p), rep("stratum", nS), rep("shape", ns), rep("anc", length(est) - 1L - p - nS - ns))
  base_sc <- if (m@scale == "AFT") "log time scale" else "log baseline rate"
  sc <- ifelse(role == "beta", if (m@scale == "AFT") "log time ratio" else if (is.na(cause)) "log hazard ratio" else "log cause-specific hazard ratio",
               ifelse(role == "baseline", base_sc,
                      ifelse(role == "stratum", paste0("difference in ", base_sc, " from the first stratum"),
                             ifelse(role == "anc", paste0("change in ", sub(":.*$", "", nm)), nm))))
  .est_frame(cause, nm, role, sc, est, .se_of(m), level, role == "beta")
}

# strata and covariates of the shape parameters, on the scale of estimation
.par_extra_lines <- function(e, level) {
  ex <- e[e$role %in% c("stratum", "anc"), , drop = FALSE]
  if (!nrow(ex)) return(character(0))
  tab <- data.frame(term = ex$term, estimate = .num(ex$estimate), ci = .ci_text(ex$lower, ex$upper, 3L), p = .pval(ex$p),
                    stringsAsFactors = FALSE)
  names(tab) <- c("", "estimate", paste(.pct(level), "CI"), "p")
  c("", "Strata and covariates of the shape parameters (scale of estimation; the shape parameters above are those of",
    "the first stratum with every shape covariate 0)", .table_lines(tab))
}

# baseline parameters on their natural scale, with Wald limits computed on the estimation scale
.natural_baseline <- function(m, level) {
  e <- .par_estimates(m, NA_integer_, level)
  e <- e[e$role %in% c("baseline", "shape"), , drop = FALSE]
  rows <- lapply(seq_len(nrow(e)), function(i) {
    r <- e[i, ]
    if (r$role == "baseline") {
      if (m@dist == "rp") list("gamma0 (intercept of the spline), all covariates 0", r$estimate, r$lower, r$upper)
      else if (m@dist == "pwexp") list("rate in the first interval exp(intercept), all covariates 0", .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
      else if (m@scale == "AFT") list("time scale exp(intercept), all covariates 0", .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
      else list("baseline rate exp(intercept), all covariates 0", .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
    } else if (m@dist == "rp") list(paste0(r$term, " (spline coefficient)"), r$estimate, r$lower, r$upper)
    else if (m@dist == "pwexp") list(sub("log rate ratio", "rate ratio against the first interval,", r$term), .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
    else if (r$term == "Q") list("Q (0: log-normal, 1: Weibull, equal to sigma: gamma)", r$estimate, r$lower, r$upper)
    else if (r$term == "shape") list("Gompertz shape a (a < 0: a fraction never fails)", r$estimate, r$lower, r$upper)
    else if (r$term == "log(shape)") list("Weibull shape (1: constant hazard, > 1 rising, < 1 falling)", .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
    else list(paste0("scale sigma of log time", if (m@dist == "weibull") " (Weibull shape = 1/sigma)" else ""), .sx_ew("exp", r$estimate), .sx_ew("exp", r$lower), .sx_ew("exp", r$upper))
  })
  data.frame(parameter = vapply(rows, `[[`, "", 1L), estimate = .num(vapply(rows, `[[`, 0, 2L)),
             ci = .ci_text(vapply(rows, `[[`, 0, 3L), vapply(rows, `[[`, 0, 4L), 3L), stringsAsFactors = FALSE)
}

# ----------------------------------------------------------------------------------------------
# readable output
# ----------------------------------------------------------------------------------------------

# one sentence per covariate effect with p < 0.05: what the ratio means for this model
.reading_lines <- function(e, xlevels, scale, what, level, ratio_label = "HR") {
  e <- e[e$role == "beta" & is.finite(e$p), , drop = FALSE]
  if (!nrow(e)) return(character(0))
  sig <- e[e$p < 0.05, , drop = FALSE]
  if (!nrow(sig)) return(c("Reading:", "  No covariate effect reached p < 0.05."))
  lab <- .pretty_terms(sig$term, xlevels)
  is_level <- grepl(": ", lab, fixed = TRUE) & grepl(" vs ", lab, fixed = TRUE)
  who <- ifelse(is_level, sub(": ", " (", lab, fixed = TRUE), paste0(lab, " (per one-unit increase"))
  who <- paste0(who, ")")
  out <- "Reading (effects with p < 0.05):"
  for (i in seq_len(nrow(sig))) {
    r <- sig$exp_estimate[i]
    rt <- .ratio_text(r, sig$exp_lower[i], sig$exp_upper[i])
    ci <- paste0(.pct(level), " CI ", rt$ci)
    sent <- if (scale == "AFT") {
      size <- if (r >= 2) paste0(rt$ratio, " times as long a") else paste0(.sx_round(.sx_ew("mul", .sx_ew("absdiff", r, 1), 100)), "% ", if (r > 1) "longer" else "shorter")
      paste0(who[i], ": ", size, " time to ", what, " (time ratio ", rt$ratio, ", ", ci, ").")
    } else {
      size <- if (r >= 2) paste0(rt$ratio, " times the") else paste0(.sx_round(.sx_ew("mul", .sx_ew("absdiff", r, 1), 100)), "% ", if (r > 1) "higher" else "lower")
      paste0(who[i], ": ", size, " rate of ", what, " (", ratio_label, " ", rt$ratio, ", ", ci, ").")
    }
    out <- c(out, paste0("  - ", sent))
  }
  out
}

# readings of effects on the cumulative incidence scale (Fine-Gray and direct models)
.reading_cif <- function(e, xlevels, link, what, level) {
  e <- e[e$role == "beta" & is.finite(e$p), , drop = FALSE]
  if (!nrow(e)) return(character(0))
  sig <- e[e$p < 0.05, , drop = FALSE]
  if (!nrow(sig)) return(c("  Reading:", "    No covariate effect reached p < 0.05."))
  lab <- .pretty_terms(sig$term, xlevels)
  is_level <- grepl(": ", lab, fixed = TRUE) & grepl(" vs ", lab, fixed = TRUE)
  who <- paste0(ifelse(is_level, sub(": ", " (", lab, fixed = TRUE), paste0(lab, " (per one-unit increase")), ")")
  out <- "  Reading (effects with p < 0.05):"
  for (i in seq_len(nrow(sig))) {
    r <- sig$exp_estimate[i]
    rt <- .ratio_text(r, sig$exp_lower[i], sig$exp_upper[i])
    ci <- paste0(.pct(level), " CI ", rt$ci)
    dir <- if (r > 1) "higher" else "lower"
    sent <- if (identical(link, "PO")) {
      size <- if (r >= 2) paste0(rt$ratio, " times the") else paste0(.sx_round(.sx_ew("mul", .sx_ew("absdiff", r, 1), 100)), "% ", dir)
      paste0(who[i], ": ", size, " odds of having had ", what, " by any time (OR ", rt$ratio, ", ", ci, ").")
    } else if (identical(link, "PH")) {
      paste0(who[i], ": ", dir, " cumulative incidence of ", what, " at every time (sHR ", rt$ratio, ", ", ci, ").")
    } else {
      paste0(who[i], ": ", dir, " cumulative incidence of ", what, " at every time (exp(b) ", rt$ratio, ", ", ci,
             "; generalized odds rate scale).")
    }
    out <- c(out, paste0("    - ", sent))
  }
  if (identical(link, "PH")) out <- c(out, "    The size of an sHR is not a ratio of risks; predict() and cif_plot() give absolute risks.")
  out
}

.fit_line <- function(m) {
  P <- length(m@coefficients)
  ic <- .sx_ic(m@loglik, P, m@n); aic <- ic$aic; bic <- ic$bic
  out <- sprintf("Fit: log-likelihood %.2f | AIC %.2f | BIC %.2f | %d parameters", m@loglik, aic, bic, P)
  df <- ncol(m@X)
  if (df > 0L && isTRUE(m@robust)) {
    # with the sandwich variance the likelihood ratio statistic has no chi-square distribution in general (clusters,
    # sampling weights); the Wald tests of the table use the robust variance
    out <- c(out, "     likelihood ratio test not shown: the standard errors are robust; the Wald tests above use them")
  } else if (df > 0L && is.finite(m@loglik_null)) {
    t <- .sx_lr(m@loglik, m@loglik_null, df); lr <- t$stat
    pv <- .pval(t$p)
    out <- c(out, sprintf("     likelihood ratio test against no covariates: chi-square %.2f on %d df, p %s",
                          lr, df, if (startsWith(pv, "<")) sub("<", "< ", pv) else paste("=", pv)))
  }
  out
}

.par_model_label <- function(dist, scale) {
  paste0(.par_label[[dist]], ", ", if (scale == "AFT") "accelerated failure time (AFT)" else "proportional hazards (PH)")
}

.render_par <- function(x, level, detail) {
  e <- estimates(x, level = level)
  cens <- sum(x@status == 0L)
  nS <- .par_nstrata_cols(x)
  mods <- c(if (!is.null(x@weights)) "case weights", if (!is.null(x@offset)) "offset",
            if (nS > 0L) paste0(nS + 1L, " strata (", paste(x@strata_vars, collapse = ", "), ")"),
            if (!is.null(x@anc)) paste0("covariates of the shape parameter", if (length(unique(x@anc$block)) > 1L) "s" else "", " ",
                                        paste(unique(x@anc$block), collapse = ", ")))
  rob <- isTRUE(x@robust)
  out <- c(paste0("Parametric survival regression: ", .par_model_label(x@dist, x@scale)),
           if (.is_ic(x)) .ic_count_line(x@interval$type)
           else paste0("  Subjects: ", x@n, "   events: ", x@nevent, "   censored: ", cens,
                       if (!is.null(x@entry)) "   delayed entry: yes" else ""),
           if (length(mods)) paste0("  Model includes: ", paste(mods, collapse = "; ")),
           if (rob) { if (is.null(x@cluster)) "  Standard errors: robust sandwich (Lin & Wei 1989)"
                      else paste0("  Standard errors: robust, clustered on ", length(unique(x@cluster)), " clusters (Lin & Wei 1989)") })
  eb <- e[e$role == "beta", , drop = FALSE]
  if (nrow(eb)) {
    lab <- if (x@scale == "AFT") c("TR", "Effect of covariates: time ratio (TR)") else c("HR", "Effect of covariates: hazard ratio (HR)")
    out <- c(out, "", lab[2L], .effect_lines(eb, lab[1L], level, x@xlevels), "",
             .reading_lines(e, x@xlevels, x@scale, x@event_label, level))
  }
  out <- c(out, .par_extra_lines(e, level))
  if (detail) {
    out <- c(out, "", "Baseline distribution (natural scale)", .table_lines(stats::setNames(.natural_baseline(x, level), c("", "estimate", paste(.pct(level), "CI")))))
  }
  out <- c(out, "", .fit_line(x))
  if (!.is_ic(x) && is.null(x@entry) && nrow(eb) > 0L)
    out <- c(out, .cindex_line(tryCatch(.sx_ew("complement", stats::predict(x, times = .sx_quantile(x@time, 0.5), type = "survival")[, 1L]),
                                        error = function(e) rep(NA_real_, length(x@time))), x@time, x@status))
  if (detail)
    out <- c(out, "",
             if (x@scale == "AFT") "TR > 1: the event happens later (times are stretched); TR < 1: earlier."
             else "HR > 1: the event occurs at a higher rate at every time; HR < 1: at a lower rate.",
             "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
             "Compare distributions with AIC(fit1, fit2) and check the fit with hazard_plot(fit).")
  c(out, .status_lines(x@converged, x@flags))
}

# the offsets of a csc() fit, for the printed reports
.csc_offset_lines <- function(x) {
  if (!.csc_has_offset(x)) return(character(0))
  co <- if (is.null(x@cause_offset_formulas)) character(0) else
    unlist(lapply(seq_len(x@K), function(k) { fm <- x@cause_offset_formulas[[k]]
      if (is.null(fm)) NULL else paste0("cause ", k, ": ", paste(deparse(fm[[2L]], width.cutoff = 500L), collapse = "")) }))
  paste0("  Offset: ", paste(c(if (!is.null(x@offset)) paste0(paste(x@offset_terms, collapse = " + "), " (all causes)"), co), collapse = "; "))
}

.render_parcsc <- function(x, level, detail) {
  e <- estimates(x, level = level)
  out <- c("Parametric cause-specific hazards",
           paste0("  Subjects: ", x@n, "   censored: ", sum(x@status == 0L),
                  if (!is.null(x@entry)) "   delayed entry: yes" else ""))
  out <- c(out, .csc_offset_lines(x))
  nS <- .par_nstrata_cols(x)
  if (nS > 0L) out <- c(out, paste0("  Strata: ", paste(x@strata_vars, collapse = ", "), " (", nS + 1L,
                                    " levels; a separate baseline per stratum for every cause)"))
  if (isTRUE(x@robust))
    out <- c(out, if (is.null(x@cluster)) "  Standard errors: robust sandwich (Lin & Wei 1989)"
                  else paste0("  Standard errors: robust, clustered on ", length(unique(x@cluster)), " clusters (Lin & Wei 1989)"))
  for (k in seq_len(x@K)) {
    m <- x@models[[k]]
    ek <- e[e$cause == k, , drop = FALSE]
    out <- c(out, "", paste0("Cause ", k, " (", m@nevent, " events): ", .par_model_label(m@dist, m@scale)))
    eb <- ek[ek$role == "beta", , drop = FALSE]
    if (nrow(eb)) {
      lab <- if (m@scale == "AFT") c("TR", "  time ratio (TR)") else c("csHR", "  cause-specific hazard ratio (csHR)")
      out <- c(out, lab[2L], .effect_lines(eb, lab[1L], level, x@xlevels),
               .reading_lines(ek, x@xlevels, m@scale, paste0("cause ", k, " among subjects still event-free"), level, "csHR"))
    }
    out <- c(out, .par_extra_lines(ek, level))
    if (detail) out <- c(out, .table_lines(stats::setNames(.natural_baseline(m, level), c("", "estimate", paste(.pct(level), "CI")))))
    out <- c(out, .fit_line(m), .status_lines(m@converged, m@flags))
  }
  ll <- logLik(x)
  out <- c(out, "", sprintf("All causes: log-likelihood %.2f | AIC %.2f", as.numeric(ll), .sx_aic(as.numeric(ll), attr(ll, "df"))),
           "Check: the cumulative incidences of all causes and the event-free probability add up to one (coherent by construction).")
  if (detail)
    out <- c(out, "",
             "csHR: effect on the rate of one cause among subjects who are still event-free.",
             "A covariate can raise the rate of a cause and still lower its cumulative incidence,",
             "because the incidence also depends on the other causes; use predict() or cif_plot() for absolute risks.")
  out
}

S7::method(print, ParCSCFit) <- function(x, level = 0.95, ...) {
  cat(.render_parcsc(x, level, FALSE), "", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}
S7::method(summary, ParCSCFit) <- function(object, level = 0.95, ...) {
  FitSummary(model_call = object@model_call, coefficients = estimates(object, level = level), tables = list(),
             text = c(.render_parcsc(object, level, TRUE), "", .method_lines(.method_keys(object))))
}

# ----------------------------------------------------------------------------------------------
# non-parametric hazard
# ----------------------------------------------------------------------------------------------

# Nelson-Aalen increments of cause k (delayed entry allowed): distinct event times, events, at risk
.na_increments <- function(time, status, k, entry = NULL) {
  n <- length(time)
  r <- .C("SX_event_counts", as.integer(n), as.double(time), as.integer(status), as.integer(k), as.integer(!is.null(entry)),
          if (is.null(entry)) double(1) else as.double(entry), et = double(n), d = double(n), Y = double(n), m = integer(1),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "event counts")
  if (!r$m) return(NULL)
  j <- seq_len(r$m)
  list(time = r$et[j], d = r$d[j], Y = r$Y[j])
}

.na_frame <- function(inc, level) {
  m <- length(inc$time)
  r <- .C("SX_na_table", as.integer(m), as.double(inc$d), as.double(inc$Y), as.double(.zq(level)), H = double(m), se = double(m),
          lower = double(m), upper = double(m), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "Nelson-Aalen estimate")
  data.frame(time = inc$time, n.risk = inc$Y, n.event = inc$d, cumhaz = r$H, se = r$se, lower = r$lower, upper = r$upper)
}

# the smoothed hazard is shown up to the last event time with at least max(10, 10% of the initial risk
# set) subjects at risk (the end of the cross-validation region in the C++ core); beyond it the
# estimate rests on a handful of subjects
.kernel_end <- function(inc) {
  need <- max(10, .sx_ew("mul", 0.1, inc$Y[1L]))
  ok <- inc$Y >= need
  if (any(ok)) max(inc$time[ok]) else inc$time[1L]
}

.kernel_frame <- function(inc, bw, boundary, grid, level, conf.type = "linear") {
  x <- .sx_seq(0, .kernel_end(inc), grid)
  r <- .C("SX_kernel_hazard", as.integer(length(inc$time)), as.double(inc$time), as.double(inc$d), as.double(inc$Y),
          as.double(if (is.null(bw)) -1 else bw), as.integer(boundary), as.integer(grid), as.double(x),
          h = double(grid), se = double(grid), bw = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "hazard_np")
  h <- r$h; se <- r$se
  # pointwise limits (Klein & Moeschberger 2003, sec. 6.2, "similarly to those for the cumulative hazard", ch. 4): linear
  # h -/+ z se cut at 0, or log-transformed h exp(-/+ z se / h); none where the estimate is not positive
  if (conf.type == "log") lim <- .sx_log_limits(h, se, .zq(level)) else {
    half <- .sx_ew("mul", se, .zq(level))
    lim <- list(lower = .sx_ew("pmax", .sx_ew("sub", h, half), 0), upper = .sx_ew("add", h, half))
    none <- !.sx_cmp("gt", h, 0)
    lim$lower[none] <- NA_real_; lim$upper[none] <- NA_real_
  }
  list(frame = data.frame(time = x, hazard = h, se = se, lower = lim$lower, upper = lim$upper), bw = r$bw)
}

#' Non-parametric hazard: Nelson-Aalen and kernel-smoothed hazard rate
#'
#' @description
#' Estimates, without any model, the cumulative hazard (Nelson-Aalen) and the hazard rate itself
#' (kernel smoothing), for every group and, with competing risks, for every cause (cause-specific
#' hazards). Delayed entry is allowed.
#'
#' \strong{Use it when} you want to see the \emph{shape} of the hazard over time (rising, falling,
#' peaking), to choose a parametric distribution for \code{\link{parsurv}} or \code{\link{csc}}, to
#' check a fitted parametric model (\code{\link{hazard_plot}} overlays both), or when there is
#' delayed entry and \code{\link{km}} cannot be used.
#'
#' \strong{Use something else when} survival probabilities are the quantity of interest
#' (\code{\link{km}}, or \code{\link{aj}} for cumulative incidences with competing risks), when
#' covariates must be adjusted for (\code{\link{cox}}, \code{\link{parsurv}}, \code{\link{csc}}), or
#' when the times are interval-censored (\code{\link{turnbull}}).
#' @param formula \code{Event(time, status) ~ 1} or \code{~ group};
#'   \code{Event(time, status, entry = entry)} for delayed entry. With status 1, 2, ... one set of
#'   curves per cause.
#' @param data a data frame.
#' @param smooth \code{TRUE} (default): also compute the kernel-smoothed hazard rate.
#' @param bw bandwidth of the smoother, in time units. \code{NULL} (default) chooses it by
#'   cross-validation, separately for every curve. A larger bandwidth gives a smoother but more biased
#'   curve; try a few values if the automatic choice looks too wiggly or too flat. With \code{boundary = TRUE} it can be at
#'   most half of the last event time of every curve.
#' @param boundary \code{TRUE} (default): boundary kernels near the ends of follow-up, so that the
#'   estimate is not biased downwards at time zero. \code{FALSE}: the plain kernel everywhere, whose estimate within one
#'   bandwidth of time zero and of the last event time is too small.
#' @param level confidence level of the pointwise intervals.
#' @param grid number of time points at which the smoothed hazard is computed (at most 1000000).
#' @param conf.type the pointwise intervals of the smoothed hazard: \code{"linear"} (default),
#'   \eqn{\hat h \pm z\, \mathrm{se}} cut at 0, or \code{"log"}, \eqn{\hat h \exp(\pm z\, \mathrm{se}/\hat h)} (both
#'   Klein and Moeschberger 2003, sec. 6.2). See Details. The limits of the cumulative hazard are always on the log scale.
#' @details
#' The cumulative hazard is \eqn{\hat H(t) = \sum_{t_j \le t} d_j / Y_j} with variance
#' \eqn{\sum d_j / Y_j^2}; limits on the log scale. The smoothed hazard is
#' \eqn{\hat h(t) = b^{-1}\sum_j K((t - t_j)/b)\, d_j / Y_j} with the Epanechnikov kernel and, within
#' one bandwidth of either end of follow-up, the boundary kernels of Mueller and Wang (1994), so the
#' estimate is not biased downwards at time zero. Its variance is \eqn{b^{-2}\sum_j K^2 d_j / Y_j^2};
#' limits by \code{conf.type}. The linear limits stay bounded (at most about \eqn{(1 + z)} times the estimate where the
#' kernel weights are positive); the log limits have coverage somewhat closer to nominal in small samples but their upper
#' bound can be many orders of magnitude above the estimate where that is close to 0. In a simulation with Weibull times
#' (\code{validation/hazard_interval}), coverage of the smoothed hazard at 95\% was 0.91 to 0.93 (linear) and 0.95 to
#' 0.96 (log) with 60 subjects, and 0.94 to 0.95 for both with 1000. The smoothed hazard is shown up to the last event time with at least
#' max(10, 10\% of the initial risk set) subjects at risk; beyond it the estimate rests on a handful of
#' subjects. The bandwidth \eqn{b} is chosen on that range from 40 values (1/50 to 1/2 of it) as the
#' largest local minimiser of the least-squares cross-validation criterion of Patil (1993), which is
#' far more stable than its global minimiser (Hall and Marron 1991), unless \code{bw} is given.
#' @section Interpreting the result:
#' The hazard \eqn{h(t)} is the instantaneous event rate among subjects still at risk, in events per
#' unit of time (0.05 per year: about 5 events per 100 person-years at that time). Its shape guides
#' the choice of distribution: constant (exponential), monotone (Weibull, Gompertz), rising then
#' falling (log-normal, log-logistic), or more complex (\code{"rp"} spline). The cumulative hazard is
#' easier to estimate and its slope is the hazard. The intervals of the smoothed hazard are wide in
#' the tails; do not over-interpret wiggles there.
#' @section Assumptions and how to check them:
#' Censoring (and delayed entry) independent of the event time within each group, as for
#' \code{\link{km}}. The kernel estimate also assumes that the hazard is smooth on the scale of the
#' bandwidth; a jump in the hazard (a change of treatment at a fixed time, for example) is blurred over
#' one bandwidth. Compare a few bandwidths (\code{bw}) to see which features are stable.
#' @section Messages and common problems:
#' \itemize{
#'   \item Warning "the smoothed hazard is zero or negative at some times": where no event lies within one bandwidth the estimate
#'     is 0, and a boundary kernel can make it slightly negative when events are few. The limits are \code{NA} there. Read
#'     these parts of the curve as not estimable and consider a larger \code{bw}, fewer groups or \code{type = "cumhaz"}. With
#'     \code{conf.type = "log"} a very small positive estimate next to such a time has very wide limits.
#'   \item "the left-hand side of the formula must be Event(time, status)"; interval-censored data
#'     (\code{Interval()}) are refused with a pointer to \code{\link{turnbull}}.
#'   \item Warning "with conf.type = \"log\" the upper limit is more than 100 times the estimate": the estimate is small next to its
#'     standard error at some times, so the log limits there say nothing (the formula gives them; it is not an error of the program);
#'     use \code{conf.type = "linear"}, whose upper limit is at most \eqn{\hat h + z\,\mathrm{se}}, or a larger \code{bw}.
#'   \item "bw must be at most half of the last event time with boundary = TRUE": the boundary kernels of the two ends of
#'     follow-up would overlap, and the estimate would be far too small. Give a smaller \code{bw}, or \code{boundary = FALSE}.
#'   \item "there are no events in the data": neither quantity can be estimated.
#'   \item A group or cause with fewer than two event times, or whose first event time is 0 and whose risk set is small
#'     afterwards, has a cumulative hazard but no smoothed hazard; \code{plot(fit)} then stops with "nothing to plot" if no
#'     curve could be smoothed, and \code{plot(fit, type = "cumhaz")} draws the cumulative hazard.
#'   \item \code{predict()}, \code{coef()} and the other generics of a regression model stop with a message.
#' }
#' @section Works with:
#' \code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{\link{hazard_plot}} (which overlays the same estimate on fitted
#' parametric models), \code{\link{dist_plot}}, and \code{sx_references(fit)}. It is a description of
#' the data, not a model: \code{predict}, \code{\link{assess}} and the other evaluators refuse it with
#' a message.
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), the Nelson-Aalen cumulative hazard agrees with
#' \code{survival::survfit(..., ctype = 1)} to rounding error (\eqn{10^{-15}}) on 81 data sets.
#' At a given bandwidth the smoothed hazard agrees with \code{muhaz::muhaz} (boundary kernels at both ends or none) to
#' \eqn{10^{-15}} without tied times; \code{muhaz} takes tied events one after the other and replaces negative estimates by 0,
#' and agrees when both are repeated. Its own global bandwidth is much smaller (median 0.08 against 0.67 with 200
#' subjects and a Weibull hazard, where the integrated squared error of the estimate was 7 times larger), because its pilot estimate is
#' little smoothed. The standard errors and limits have no counterpart there.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{HazardFit}: \code{fit@cumhaz} and \code{fit@hazard} are lists of data
#' frames (one per group and cause) with the estimates and limits; \code{fit@bandwidth} holds the
#' bandwidths. Methods: \code{print}; \code{summary(fit, times)}, the numbers at risk and the cumulative hazard with its
#' limits at the given times (default: about five round times over the follow-up); \code{as.data.frame(fit, type)}, all
#' curves in one data frame, with \code{type = "hazard"} (default) or \code{"cumhaz"}; and
#' \code{plot(fit, type = c("hazard", "cumhaz"))}.
#' @references
#' Nelson W (1972) Theory and applications of hazard plotting for censored failure data.
#'   Technometrics 14:945-966.
#'
#' Aalen O (1978) Nonparametric inference for a family of counting processes. Annals of Statistics
#'   6:701-726.
#'
#' Ramlau-Hansen H (1983) Smoothing counting process intensities by means of kernel functions.
#'   Annals of Statistics 11:453-466.
#'
#' Mueller HG, Wang JL (1994) Hazard rate estimation under random censoring with varying kernels and
#'   bandwidths. Biometrics 50:61-76.
#'
#' Patil PN (1993) On the least squares cross-validation bandwidth in hazard rate estimation. Annals
#'   of Statistics 21:1792-1810.
#'
#' Hall P, Marron JS (1991) Local minima in cross-validation functions. Journal of the Royal
#'   Statistical Society, Series B 53:245-252.
#'
#' All references: \code{sx_references("hazard_np")}.
#' @seealso
#' \code{\link{hazard_plot}} (fitted against non-parametric), \code{\link{dist_plot}}, \code{\link{km}},
#' \code{\link{parsurv}}.
#' @examples
#' set.seed(3)
#' d <- data.frame(time = rweibull(300, 1.5, 3), status = 1, arm = rep(c("A", "B"), 150))
#' hz <- hazard_np(Event(time, status) ~ arm, d)
#' hz                                # bandwidths chosen
#' plot(hz)                          # a rising hazard: Weibull with shape > 1
#' plot(hz, type = "cumhaz")
#' summary(hz, times = 1:3)          # cumulative hazard at 1, 2 and 3
#' head(as.data.frame(hz))           # the smoothed curves as a table
#'
#' ## a fixed, wider bandwidth for a smoother curve
#' plot(hazard_np(Event(time, status) ~ 1, d, bw = 1.5))
#' @export
hazard_np <- function(formula, data, smooth = TRUE, bw = NULL, boundary = TRUE, level = 0.95, grid = 201L,
                      conf.type = c("linear", "log")) {
  .sx_check_args()
  conf.type <- match.arg(conf.type)
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  f <- .sx_groups(formula, data, what = "hazard_np()", entry_ok = TRUE)
  K <- max(f$status, 1L)
  cum <- list(); haz <- list(); bws <- NULL
  for (g in levels(f$group)) for (k in seq_len(K)) {
    sel <- f$group == g
    inc <- .na_increments(f$time[sel], f$status[sel], k, if (is.null(f$entry)) NULL else f$entry[sel])
    if (is.null(inc)) next
    key <- if (K > 1L) paste0(g, " | cause ", k) else g
    cum[[key]] <- cbind(group = g, cause = k, .na_frame(inc, level))
    if (smooth && length(inc$time) >= 2L && .kernel_end(inc) > 0) {
      # the boundary kernels are defined for b <= R / 2, R the last event time (Mueller & Wang 1994, sec. 2)
      last <- max(inc$time)
      if (boundary && !is.null(bw) && .sx_cmp("gt", .sx_ew("mul", bw, 2), last))
        stop("hazard_np(): bw must be at most half of the last event time with boundary = TRUE (the boundary kernels of the two ends would overlap): ",
             "at most ", format(.sx_ew("mul", last, 0.5), digits = 3), " for the curve '", key, "'; give a smaller bw, or boundary = FALSE", call. = FALSE)
      kf <- .kernel_frame(inc, bw, boundary, grid, level, conf.type)
      haz[[key]] <- cbind(group = g, cause = k, kf$frame)
      bws <- rbind(bws, data.frame(group = g, cause = k, bandwidth = kf$bw, events = sum(inc$d)))
    }
  }
  if (!length(cum)) stop("hazard_np(): there are no events in the data", call. = FALSE)
  # no limits where the estimate is not positive
  none <- names(haz)[vapply(haz, function(h) anyNA(h$lower), logical(1))]
  if (length(none))
    warning("hazard_np(): the smoothed hazard is zero or negative at some times (no event within one bandwidth, or a boundary kernel ",
            "with few events); the confidence limits are NA there. Curves: ", paste(none, collapse = ", "), call. = FALSE)
  if (conf.type == "log") {
    wide <- names(haz)[vapply(haz, function(h) { ok <- is.finite(h$upper) & is.finite(h$hazard) & h$hazard > 0; any(h$upper[ok] > .sx_ew("mul", h$hazard[ok], 100)) }, logical(1))]
    if (length(wide))
      warning("hazard_np(): with conf.type = \"log\" the upper limit is more than 100 times the estimate at some times (the estimate is small ",
              "next to its standard error), so these limits say nothing; use conf.type = \"linear\", or a larger bw. Curves: ",
              paste(wide, collapse = ", "), call. = FALSE)
  }
  HazardFit(model_call = cl, settings = .sx_settings(), cumhaz = cum, hazard = haz, bandwidth = bws, K = as.integer(K), level = level,
            time = f$time, status = f$status, group = f$group, entry = f$entry)
}

.hazard_head <- function(x)
  c(paste0("Non-parametric hazard", if (x@K > 1L) " (cause-specific)"),
    paste0("  Nelson-Aalen cumulative hazard", if (!is.null(x@bandwidth))
      paste0("; kernel-smoothed hazard (Epanechnikov, ", if (isFALSE(x@settings$args$boundary)) "no boundary correction)" else "boundary-corrected)")))

S7::method(print, HazardFit) <- function(x, ...) {
  cat(.hazard_head(x), "", sep = "\n")
  if (!is.null(x@bandwidth)) {
    b <- x@bandwidth
    df <- data.frame(curve = if (x@K > 1L) paste0(b$group, ", cause ", b$cause) else b$group,
                     events = b$events, bandwidth = .num(b$bandwidth, 3L), stringsAsFactors = FALSE)
    names(df) <- c("", "events", "bandwidth")
    cat(.table_lines(df), sep = "\n")
    cat("\n  The bandwidth is the half-width of the time window over which events are averaged;\n")
    cat("  it was ", if (is.null(x@settings$args$bw)) "chosen by cross-validation" else "given (bw)", ". plot(x) draws the hazard over time.\n", sep = "")
  } else cat("  No smoothed hazard. plot(x, type = \"cumhaz\") draws the cumulative hazard.\n")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}

# the cumulative hazard of every curve at given times: the step function of the estimate
S7::method(summary, HazardFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  if (is.null(times)) times <- .default_times(max(object@time))
  tabs <- lapply(object@cumhaz, function(cv) {
    at <- function(v) .step_at(cv$time, cv[[v]], times, 0)
    data.frame(time = times, n.risk = .at_risk(object, cv$group[1L], times), cumhaz = at("cumhaz"), se = at("se"), lower = at("lower"), upper = at("upper"))
  })
  text <- .hazard_head(object)
  for (k in names(tabs)) {
    tb <- tabs[[k]]
    df <- data.frame(time = format(tb$time, trim = TRUE), at.risk = tb$n.risk, cumhaz = .num(tb$cumhaz, 3L), ci = .ci_text(tb$lower, tb$upper, 3L),
                     stringsAsFactors = FALSE)
    names(df) <- c("time", "at risk", "cumulative hazard", paste(.pct(object@level), "CI"))
    text <- c(text, "", if (length(tabs) > 1L) paste0("Curve: ", k), .table_lines(df))
  }
  FitSummary(model_call = object@model_call, coefficients = object@bandwidth, tables = tabs, text = text)
}

S7::method(as.data.frame, HazardFit) <- function(x, ..., type = c("hazard", "cumhaz")) {
  .sx_check_args()
  type <- match.arg(type)
  curves <- if (type == "hazard") x@hazard else x@cumhaz
  if (!length(curves)) stop("as.data.frame(): no smoothed hazard was computed; use type = \"cumhaz\"", call. = FALSE)
  out <- do.call(rbind, unname(curves))
  rownames(out) <- NULL
  out
}

# ----------------------------------------------------------------------------------------------
# plots of hazards
# ----------------------------------------------------------------------------------------------
# the curves of a figure: the cumulative hazard starts at 0 at time 0
.hazard_curves <- function(x, type) {
  if (type == "hazard") return(x@hazard)
  lapply(x@cumhaz, function(d) { o <- d[1L, ]; o[c("time", "n.event", "cumhaz", "se", "lower", "upper")] <- 0; rbind(o, d) })
}

.band <- function(x, lo, hi, col) {
  ok <- is.finite(lo) & is.finite(hi)
  if (sum(ok) < 2L) return(invisible())
  graphics::polygon(c(x[ok], rev(x[ok])), c(lo[ok], rev(hi[ok])), col = grDevices::adjustcolor(col, 0.15), border = NA)
}

S7::method(plot, HazardFit) <- function(x, type = c("hazard", "cumhaz"), conf.int = TRUE, cause = NULL, col = NULL, lty = NULL, lwd = 2,
                                       title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, main = NULL, legend = TRUE, cex = 0.85, ...) {
  .sx_check_args()
  type <- match.arg(type)
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  curves <- .hazard_curves(x, type)
  if (!length(curves)) stop("nothing to plot: no smoothed hazard was computed; use type = \"cumhaz\"", call. = FALSE)
  if (!is.null(cause) && !all(cause %in% seq_len(x@K))) stop("cause must be one of 1 to ", x@K, call. = FALSE)
  causes <- if (is.null(cause)) seq_len(x@K) else as.integer(cause)
  groups <- levels(x@group)
  col <- if (is.null(col)) rep_len(.okabe_ito, length(groups)) else rep_len(col, length(groups))
  lb <- .sx_text_set(list(title = NULL, sub = paste0(if (type == "hazard") "Smoothed hazard" else "Cumulative hazard", " by group",
                                                      if (conf.int) ", pointwise intervals" else ""),
                          xlab = "Time", ylab = if (type == "hazard") "Hazard (events per unit time)" else "Cumulative hazard"), title, subtitle, xlab, ylab, caption)
  lty <- .sx_lty(length(groups), lty)
  leg <- if (legend && length(groups) > 1L) groups else NULL
  op <- graphics::par(mfrow = c(1L, length(causes)), cex = cex, mar = c(4.5, 4.5, 2.6, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb, leg)
  for (k in causes) {
    cs <- Filter(function(d) d$cause[1L] == k, curves)
    if (!length(cs)) next
    yv <- unlist(lapply(cs, function(d) c(d[[type]], if (conf.int) d$upper)))
    top <- max(yv[is.finite(yv)], 0)
    if (type == "hazard") top <- min(top, .sx_ew("mul", max(unlist(lapply(cs, `[[`, type)), 0, na.rm = TRUE), 4))
    graphics::plot(range(unlist(lapply(cs, `[[`, "time"))), c(0, top), type = "n", xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (is.null(lb$ylab)) "" else lb$ylab, main = if (x@K > 1L) paste("Cause", k) else "", font.main = 1, ...)
    for (d in cs) {
      i <- match(d$group[1L], groups)
      if (conf.int && type == "cumhaz") .band(.sx_stair_x(d$time), .sx_stair_y(d$lower), .sx_stair_y(d$upper), col[i])
      else if (conf.int) .band(d$time, d$lower, d$upper, col[i])
      graphics::lines(d$time, d[[type]], col = col[i], lwd = lwd, lty = lty[i], type = if (type == "cumhaz") "s" else "l")
    }
  }
  .sx_outer_close(lb, leg, 0.8, col = col, lwd = lwd, lty = lty)
  invisible(x)
}

#' Fitted hazard, cumulative hazard and survival of parametric models
#'
#' @description
#' Draws the fitted hazard (or cumulative hazard, or survival) of one or several parametric models at
#' typical or chosen covariate values, with delta-method confidence bands, and overlays the
#' non-parametric estimate of the same data (\code{\link{hazard_np}}, Nelson-Aalen or
#' Kaplan-Meier) as a reference. Agreement of the fitted and the non-parametric curve is the visual
#' check of the chosen distribution.
#'
#' \strong{Use it when} a parametric model (\code{\link{parsurv}}, or \code{\link{csc}} with a
#' parametric baseline) has been fitted and its distribution is to be checked against the data, or
#' several distributions are to be compared visually.
#' @param x a model fitted by \code{\link{parsurv}} or by \code{\link{csc}} with a parametric
#'   baseline, or a list of such models with the same event types, fitted to the same data. The names of the list are the names of the
#'   curves; a model without a name is called by its distribution.
#' @param newdata data frame of covariate values, one curve per row; default typical values (mean of
#'   numeric covariates, most frequent level of categorical covariates). A model with an offset
#'   (\code{offset()}, or \code{cause_offset} of \code{\link{csc}}) needs the offset variables in
#'   \code{newdata}; the typical values have each offset at its sample mean. Rows with missing values are refused.
#' @param type \code{"hazard"}, \code{"cumhaz"} or \code{"survival"} (with several causes the probability of no event of any cause).
#' @param cause causes to show (cause-specific models); default all. Not used with \code{type = "survival"}.
#' @param reference overlay the non-parametric estimate of all subjects of the first model, computed without case weights. It is a
#'   fair check of the fitted curve without covariates, and an approximate one at typical covariate values. Interval-censored data have
#'   the Turnbull estimate, and none for \code{type = "hazard"}.
#' @param conf.int draw pointwise confidence bands.
#' @param level confidence level.
#' @param times time grid, at least two different times; default 201 points up to the largest observed time.
#' @param col,lty,lwd colours, line types and line width of the models; colours and types are recycled. When not given, every curve has a
#'   colour and a line type of its own; the non-parametric estimate is grey and dashed.
#' @param title,subtitle,xlab,ylab,caption the texts of the figure: the package text when not given (no title; the subtitle names
#'   the quantity and the intervals), a string to replace it, \code{NULL} to remove it. \code{caption} is a note under the
#'   figure (none by default). With several causes the texts and the legend belong to the whole figure.
#' @param main earlier name of \code{title}.
#' @param legend draw a legend.
#' @param cex character expansion.
#' @param ... passed to \code{plot.default}.
#' @section Interpreting the plot:
#' The non-parametric curve (dashed, grey) should run close to the fitted curve, inside its confidence band for most of the
#' range where many subjects are at risk; the bands belong to the fitted models. Systematic departures (a fitted monotone hazard where the
#' non-parametric one rises and falls, for example) suggest another distribution: try a log-normal
#' or log-logistic, or the flexible \code{"rp"} spline, and compare them with \code{AIC()}. Departures
#' in the far tail, where few subjects remain, matter less.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' invisibly, a data frame of the plotted curves.
#' @references
#' Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
#'   2nd ed. Springer, Chapter 12.
#'
#' Nelson W (1972) Theory and applications of hazard plotting for censored failure data.
#'   Technometrics 14:945-966.
#'
#' Ramlau-Hansen H (1983) Smoothing counting process intensities by means of kernel functions. Annals
#'   of Statistics 11:453-466.
#'
#' Mueller HG, Wang JL (1994) Hazard rate estimation under random censoring with varying kernels and
#'   bandwidths. Biometrics 50:61-76.
#'
#' All references: \code{sx_references("hazard_plot")}.
#' @seealso
#' \code{\link{hazard_np}}, \code{\link{dist_plot}}, \code{\link{parsurv}}, \code{\link{csc}},
#' \code{\link{cure}}.
#' @param engine \code{"base"} (default, no dependencies) or \code{"ggplot2"}, which needs \pkg{ggplot2} and returns an
#'   ordinary \code{ggplot} object with the same content and texts.
#' @examples
#' set.seed(1)
#' n <- 300
#' t <- rweibull(n, shape = 1.5, scale = 4); cens <- runif(n, 0, 8)
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = rnorm(n))
#' fits <- list(Weibull = parsurv(Event(time, status) ~ x, d),
#'              exponential = parsurv(Event(time, status) ~ x, d, baseline = "exponential"))
#' hazard_plot(fits)
#' hazard_plot(fits, type = "cumhaz")
#' @export
hazard_plot <- function(x, newdata = NULL, type = c("hazard", "cumhaz", "survival"), cause = NULL, reference = TRUE,
                        conf.int = TRUE, level = 0.95, times = NULL, col = NULL, lty = NULL, lwd = 2, title = NULL, subtitle = .sx_auto,
                        xlab = .sx_auto, ylab = .sx_auto, caption = NULL, main = NULL, legend = TRUE, cex = 0.85, engine = c("base", "ggplot2"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  type <- match.arg(type); engine <- match.arg(engine)
  if (is.null(title)) title <- main                    # `main` is the earlier name of `title`
  models <- if (is.list(x) && !S7::S7_inherits(x)) x else list(x)
  if (!length(models) || is.data.frame(x)) stop("hazard_plot() takes models fitted by parsurv() or csc() with a parametric baseline", call. = FALSE)
  ok <- vapply(models, function(m) S7::S7_inherits(m, ParSurvFit) || S7::S7_inherits(m, ParCSCFit), logical(1))
  if (!all(ok)) stop("hazard_plot() takes models fitted by parsurv() or csc() with a parametric baseline", call. = FALSE)
  names(models) <- .hazard_plot_names(models)
  ref <- models[[1L]]
  ic <- .is_ic(ref)
  K <- if (S7::S7_inherits(ref, ParCSCFit)) ref@K else 1L
  if (!is.null(cause)) {
    if (!S7::S7_inherits(ref, ParCSCFit)) .sx_check_cause("single", cause, "hazard_plot()")
    else if (type == "survival") stop("type = \"survival\" is the survival from all causes; cause = does not apply", call. = FALSE)
    else if (!all(cause %in% seq_len(K))) stop("cause must be one of 1 to ", K, call. = FALSE)
  }
  .hazard_plot_same(models, type, reference)
  causes <- if (type == "survival") 0L else if (is.null(cause)) seq_len(K) else unique(as.integer(cause))
  tg <- if (is.null(times)) .sx_seq(0, max(ref@time), 201L) else sort(unique(times))
  tg_pos <- if (type == "hazard") tg[tg > 0] else tg
  if (length(tg_pos) < 2L) stop("hazard_plot(): times must have at least two different values", if (type == "hazard") " larger than 0", call. = FALSE)
  # the rows of every model: a parametric survival model may have strata, shape covariates or an offset, so its design is
  # built from newdata (or its typical profile) by itself
  rows_of <- function(m) {
    if (S7::S7_inherits(m, ParSurvFit)) {
      if (is.null(newdata)) return(.par_profile(m))
      return(list(D = .par_design(m, newdata), labels = .newdata_labels(m, newdata)))
    }
    # parametric cause-specific hazards: stratum indicators and the offsets of the K causes of the rows (typical profile: one
    # row per stratum, offsets at their sample means)
    if (is.null(newdata)) { pf <- .parcsc_profile(m); return(list(D = pf, labels = pf$labels)) }
    list(D = .parcsc_design(m, newdata), labels = .newdata_labels(m, newdata))
  }
  row_of <- function(D, i) list(X = D$X[i, , drop = FALSE], offset = if (is.null(D$offset)) NULL else D$offset[i],
                                V = if (is.null(D$V)) NULL else D$V[i, , drop = FALSE], vuse = D$vuse)
  curves <- list()
  for (nm in names(models)) {
    m <- models[[nm]]
    rows <- rows_of(m)
    if (!is.null(newdata)) .complete_rows(rows$D, "hazard_plot()")
    for (k in causes) for (i in seq_len(nrow(rows$D$X))) {
      pr <- if (S7::S7_inherits(m, ParCSCFit)) {
        Di <- .parcsc_rows(rows$D, i)
        if (type == "survival") .parcsc_predict_D(m, Di, tg_pos, 0L, conf.int, level)
        else .par_predict_D(m@models[[k]], .parcsc_cause_D(m, k, Di), tg_pos, type, conf.int, level)
      } else .par_predict_D(m, row_of(rows$D, i), tg_pos, type, conf.int, level)
      est <- if (conf.int) pr$est else pr
      curves[[length(curves) + 1L]] <- data.frame(model = nm, cause = k, profile = unname(rows$labels[i]), time = tg_pos,
        value = as.numeric(est), lower = if (conf.int) as.numeric(pr$lower) else NA_real_, upper = if (conf.int) as.numeric(pr$upper) else NA_real_,
        stringsAsFactors = FALSE)
    }
  }
  d <- do.call(rbind, curves)
  # reference: non-parametric estimate of all subjects
  refd <- NULL
  if (reference && ic && type != "hazard") {
    # interval-censored data: the Turnbull estimate (survival, or minus its log)
    tb <- .tb_fit(ref@interval$left, ref@interval$right)
    sc <- .tb_steps(tb)
    v <- if (type == "survival") sc$surv else .sx_ew("neglog_floor", sc$surv)
    ok <- is.finite(v) & (type == "survival" | sc$surv > 0)
    refd <- data.frame(cause = 0L + (type != "survival"), time = sc$time[ok], value = v[ok], step = FALSE)
  } else if (reference && !ic) {
    st <- if (S7::S7_inherits(ref, ParCSCFit)) ref@status else ref@status
    refd <- do.call(rbind, lapply(causes, function(k) {
      kk <- if (k == 0L) NULL else k
      if (type == "survival") {
        inc <- .na_increments(ref@time, as.integer(st > 0L), 1L, ref@entry)
        if (is.null(inc)) return(NULL)
        s <- .sx_np_curve_inc(inc$d, inc$Y, "km")
        return(data.frame(cause = k, time = c(0, inc$time), value = c(1, s), step = TRUE))
      }
      inc <- .na_increments(ref@time, st, kk, ref@entry)
      if (is.null(inc)) return(NULL)
      if (type == "cumhaz") { nf <- .na_frame(inc, level); return(data.frame(cause = k, time = c(0, nf$time), value = c(0, nf$cumhaz), step = TRUE)) }
      if (length(inc$time) < 2L || !(.kernel_end(inc) > 0)) return(NULL)
      kf <- .kernel_frame(inc, NULL, TRUE, 201L, level)$frame
      data.frame(cause = k, time = kf$time, value = kf$hazard, step = FALSE)
    }))
  }
  if (!is.null(refd) && nrow(refd)) refd <- .sx_rbind(lapply(split(refd, refd$cause), function(q) {        # not beyond the times of the figure
    in_range <- q$time <= max(tg); o <- q[in_range, , drop = FALSE]
    if (nrow(o) && q$step[1L] && !all(in_range)) { last <- o[nrow(o), ]; last$time <- max(tg); o <- rbind(o, last) }
    o
  }))
  keys <- unique(paste(d$model, d$profile, sep = " | "))
  lab <- if (length(unique(d$profile)) == 1L) unique(d$model) else if (length(unique(d$model)) == 1L) unique(d$profile) else keys
  col <- if (is.null(col)) rep_len(.okabe_ito, length(keys)) else rep_len(col, length(keys))
  lb <- .sx_text_set(list(title = NULL, sub = paste0(switch(type, hazard = "Hazard", cumhaz = "Cumulative hazard", survival = "Survival"),
                                                      " of the fitted parametric model", if (conf.int) paste0(", ", format(100 * level), "% pointwise intervals") else ""),
                          xlab = "Time", ylab = switch(type, hazard = "Hazard (events per unit time)", cumhaz = "Cumulative hazard", survival = "Event-free probability")),
                     title, subtitle, xlab, ylab, caption)
  lty <- .sx_lty(length(keys), lty, skip = if (!is.null(refd) && nrow(refd)) 2L)      # dashed: the non-parametric estimate
  if (engine == "ggplot2")
    return(.hazard_plot_gg(d, refd, causes, K, keys, lab, lb, col, lty, lwd, type, ic, conf.int, legend))
  op <- graphics::par(mfrow = c(1L, length(causes)), cex = cex); on.exit(graphics::par(op))
  lg_all <- c(lab, if (!is.null(refd) && nrow(refd)) if (ic) "Turnbull NPMLE (all subjects)" else "non-parametric (all subjects)")
  lg_all <- if (legend) lg_all else NULL
  several <- length(causes) > 1L                           # with several panels the texts and the legend belong to the whole figure
  if (several) { graphics::par(mar = c(4.5, 4.5, 2.6, 1)); .sx_outer_open(lb, lg_all, 0.85) } else .sx_base_margins(lb, lg_all, 0.85, left = 4.5, top = 1.2 + if (K > 1L && causes[1L] > 0L) .sx_panel_lines else 0)
  look <- list(col = c(col, "grey45")[seq_along(lg_all)], lty = .sx_lty_c(lty, 2L)[seq_along(lg_all)])
  for (k in causes) {
    dk <- d[d$cause == k, , drop = FALSE]; rk <- if (is.null(refd)) NULL else refd[refd$cause == k, , drop = FALSE]
    yv <- c(dk$value, if (conf.int) dk$upper, if (!is.null(rk)) rk$value)
    yv <- yv[is.finite(yv)]
    ylim <- if (type == "survival") c(0, 1) else c(0, if (length(yv)) .sx_quantile(yv, 0.995) * 1.05 else 1)
    ttl <- if (k > 0L && K > 1L) paste0("Cause ", k) else ""
    .sx_canvas(list(...), range(tg), ylim, type = "n", xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab, main = if (several) ttl else "", font.main = 1)
    if (!is.null(rk) && nrow(rk)) graphics::lines(rk$time, rk$value, type = if (rk$step[1L]) "s" else "l", col = "grey45", lwd = lwd, lty = 2)
    for (j in seq_along(keys)) {
      dj <- dk[paste(dk$model, dk$profile, sep = " | ") == keys[j], , drop = FALSE]
      if (!nrow(dj)) next
      if (conf.int) .band(dj$time, dj$lower, dj$upper, col[j])
      graphics::lines(dj$time, dj$value, col = col[j], lwd = lwd, lty = lty[j])
    }
    if (!several && !is.null(lg_all)) .sx_legend_below(lg_all, col = look$col, lwd = lwd, lty = look$lty, cex = 0.85)
    if (!several) .sx_decorate(lb, lg_all, 0.85, panel = ttl)
  }
  if (several) .sx_outer_close(lb, lg_all, 0.85, col = look$col, lwd = lwd, lty = look$lty)
  invisible(d)
}

# The names of the models: those given; a model without one has the name of its distribution, with its number where two are alike.
.hazard_plot_names <- function(models) {
  nm <- names(models); if (is.null(nm)) nm <- rep("", length(models))
  none <- is.na(nm) | !nzchar(nm)
  if (anyDuplicated(nm[!none])) stop("hazard_plot(): the names of the models must differ from each other", call. = FALSE)
  nm[none] <- vapply(models[none], .par_name, character(1))
  again <- none & nm %in% nm[duplicated(nm)]
  nm[again] <- paste0(nm[again], " (model ", which(again), ")")
  nm
}

# Models in one figure: the same event types, and a warning when the reference curve belongs to the data of the first model only.
.hazard_plot_same <- function(models, type, reference) {
  if (length(models) < 2L) return(invisible())
  K <- vapply(models, function(m) if (S7::S7_inherits(m, ParCSCFit)) as.integer(m@K) else 0L, integer(1))
  if (type != "survival" && length(unique(K)) > 1L)
    stop("hazard_plot(): the models have different event types (", paste0("'", names(models), "': ", ifelse(K > 0L, paste(K, "causes"), "one event type"), collapse = ", "),
         "); draw their hazards in separate figures, or use type = \"survival\"", call. = FALSE)
  if (!reference) return(invisible())
  outcome <- function(m) if (.is_ic(m)) list(m@interval$left, m@interval$right) else
    list(as.numeric(m@time), if (type == "survival") m@status > 0L else as.integer(m@status), if (!is.null(m@entry)) as.numeric(m@entry))
  first <- outcome(models[[1L]])
  other <- !vapply(models, function(m) identical(outcome(m), first), logical(1))
  if (any(other)) warning("hazard_plot(): ", paste0("'", names(models)[other], "'", collapse = ", "), " was not fitted to the times and events of '", names(models)[1L],
                          "' (another data set, or rows removed for missing values); the non-parametric curve is that of '", names(models)[1L], "'", call. = FALSE)
}

# Rows of a design built from newdata: at least one, and none with a missing value.
.complete_rows <- function(D, fn) {
  if (!nrow(D$X)) stop(fn, ": newdata has no rows", call. = FALSE)
  n <- nrow(D$X); bad <- logical(n)
  look <- function(v) {
    if (is.list(v)) lapply(v, look)
    else if (length(v) && NROW(v) == n && !is.character(v)) bad <<- bad | !stats::complete.cases(v)
    invisible()
  }
  look(unclass(D)[setdiff(names(D), c("labels", "vuse"))])
  if (any(bad)) stop(fn, ": newdata has missing values in row(s) ", paste(which(bad), collapse = ", "), call. = FALSE)
}

# Predicted curves, one row per row of newdata: none may be missing.
.known_curves <- function(P, fn) .complete_rows(list(X = P), fn)

.par_name <- function(m) {
  if (S7::S7_inherits(m, ParCSCFit)) paste0(paste(unique(.par_label[m@dist]), collapse = "/"), " cause-specific")
  else paste0(.par_label[[m@dist]], " ", m@scale)
}
