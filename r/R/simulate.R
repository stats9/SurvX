# Simulation of survival and competing-risks data with known truth (stage SIM1, docs/SIMULATE_DESIGN.md). Layout only: every random draw and
# every number (hazards, inversion, truth) comes from the core (`sc_sim_cs`, `sc_sim_cs_truth`; survcore/simulate.hpp); the R code builds the
# design matrices, maps the natural parameters to the estimation scale through the elementwise core, and arranges the results.

.sim_dist <- c(exponential = 0L, weibull = 1L, gompertz = 2L, lognormal = 3L, loglogistic = 4L, gengamma = 5L, rp = 6L, pwexp = 7L)
.sim_default_scale <- c(exponential = "PH", weibull = "PH", gompertz = "PH", lognormal = "AFT", loglogistic = "AFT", gengamma = "AFT", rp = "PH", pwexp = "PH")

# the design matrix of a one-sided formula of the simulator, without its intercept. A formula whose terms are plain numeric columns of the data
# needs no model frame: the matrix is the one model.matrix() would give (same columns, same order, same names). offset() is refused: a model
# matrix has no column for it, so it would be left out without a word.
.sim_mm <- function(fm, data, n, what, element = "offset") {
  bad <- function(e) stop(what, ": the formula cannot be evaluated in 'data': ", conditionMessage(e), call. = FALSE)
  tt <- tryCatch(stats::terms(fm, data = data), error = bad)
  if (!is.null(attr(tt, "offset"))) stop(what, ": offset() cannot be used in this formula", if (nzchar(element)) paste0("; give the known term as the element '", element, "', for example ", element, " = ~ log(exposure)"), call. = FALSE)
  if ("." %in% all.vars(fm)) stop(what, ": write out the covariates of the formula instead of the dot", call. = FALSE)
  tl <- attr(tt, "term.labels")
  if (length(tl) && all(tl %in% names(data))) {
    cols <- data[tl]
    if (all(vapply(cols, function(v) is.numeric(v) && !is.object(v) && is.null(dim(v)), NA)) && !anyNA(cols)) {
      m <- matrix(unlist(cols, use.names = FALSE), ncol = length(tl), dimnames = list(NULL, tl))
      storage.mode(m) <- "double"
      return(m)
    }
  }
  mm <- tryCatch(stats::model.matrix(fm, data), error = bad)
  if (nrow(mm) != n) stop(what, ": the formula dropped rows with missing values; give complete covariates", call. = FALSE)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

# one specification (a cause or the censoring model) -> list(dist, aft, cols (design matrix), coef names, theta (estimation scale), knots)
# time-varying effects of one cause (stage SIM3, slice 1): one term per covariate column and form; R lays the columns out, the core
# (sc_sim_tt) evaluates them. For steps the stated coefficients are the departures of each interval from the main coefficient, so the
# core, whose term is I(t > cut), receives the successive differences.
.sim_tt_parse <- function(tt, data, n, what) {
  what <- paste0(what, ": 'tt'")
  if (!is.list(tt) || !length(tt)) stop(what, " must be a list (formula, g, coef, cuts) or a list of such lists", call. = FALSE)
  if (!is.null(tt$formula) || !is.null(tt$g) || !is.null(tt$coef)) tt <- list(tt)
  W <- list(); type <- integer(0); cut <- numeric(0); coef <- numeric(0); lab <- character(0); last <- Inf; err <- numeric(0)
  for (el in tt) {
    if (!is.list(el) || is.null(names(el)) || length(setdiff(names(el), c("formula", "g", "coef", "cuts", "grid"))))
      stop(what, ": each time-varying effect is a list with the elements formula, g, coef and, for g = \"step\", cuts or, for a function g, grid", call. = FALSE)
    g <- el[["g"]]
    user <- is.function(g)
    if (!user && (!is.character(g) || length(g) != 1L || !g %in% c("linear", "log", "step")))
      stop(what, ": 'g' must be \"linear\" (effect proportional to t), \"log\" (to log t), \"step\" (constant between 'cuts') or a function of time with 'grid'", call. = FALSE)
    if (!user && !is.null(el[["grid"]])) stop(what, ": 'grid' belongs to a function g", call. = FALSE)
    fm <- el[["formula"]]
    if (!inherits(fm, "formula") || length(fm) != 2L) stop(what, ": 'formula' must be one-sided, for example ~ x1", call. = FALSE)
    if (is.null(data)) stop(what, " needs 'data' or 'covariates'", call. = FALSE)
    X <- .sim_mm(fm, data, n, what, "")
    q <- ncol(X); cn <- colnames(X)
    if (!q) stop(what, ": the formula has no covariate", call. = FALSE)
    cf <- el[["coef"]]
    if (!is.numeric(cf) || anyNA(cf) || any(!is.finite(cf))) stop(what, ": 'coef' must be finite numbers", call. = FALSE)
    if (!user && g == "step") {
      cuts <- el[["cuts"]]
      if (!is.numeric(cuts) || !length(cuts) || anyNA(cuts) || any(!is.finite(cuts)) || any(cuts <= 0) || is.unsorted(cuts, strictly = TRUE))
        stop(what, ": 'cuts' must be increasing positive times", call. = FALSE)
      J <- length(cuts)
      ok <- if (is.matrix(cf)) nrow(cf) == q && ncol(cf) == J else (q == 1L && length(cf) == J) || (J == 1L && length(cf) == q)
      if (!ok) stop(what, ": 'coef' needs one value per covariate column (", paste(cn, collapse = ", "), ") and interval after a cut: a ", q, " x ", J, " matrix", call. = FALSE)
      cf <- matrix(as.double(cf), q, J)
      for (l in seq_len(q)) for (j in seq_len(J)) {
        W[[length(W) + 1L]] <- X[, l]; type <- c(type, 2L); cut <- c(cut, cuts[j])
        coef <- c(coef, if (j == 1L) cf[l, 1L] else .sx_ew("sub", cf[l, j], cf[l, j - 1L]))
        lab <- c(lab, paste0(cn[l], " x I(t > ", format(cuts[j]), ")"))
      }
    } else {
      if (!is.null(el[["cuts"]])) stop(what, ": 'cuts' belongs to g = \"step\" only", call. = FALSE)
      if (!is.null(names(cf))) {
        if (!setequal(names(cf), cn) || anyDuplicated(names(cf))) stop(what, ": the names of 'coef' (", paste(names(cf), collapse = ", "), ") must be the covariate columns (", paste(cn, collapse = ", "), ")", call. = FALSE)
        cf <- cf[cn]
      } else if (length(cf) != q) stop(what, ": 'coef' needs ", q, " values (", paste(cn, collapse = ", "), ")", call. = FALSE)
      if (user) {
        grid <- .sim_grid(el[["grid"]], what)
        v <- .sim_user_values(g, grid, what, "g")
        J <- length(grid)
        mid <- .sx_ew("div", .sx_ew("add", grid[-J], grid[-1L]), 2)
        e <- max(.sx_ew("abs", .sx_ew("sub", .sim_user_values(g, mid, what, "g"), .sx_ew("div", .sx_ew("add", v[-J], v[-1L]), 2))))
        err <- c(err, e); last <- min(last, grid[J])
        for (l in seq_len(q)) {
          W <- c(W, rep(list(X[, l]), J)); type <- c(type, 3L, rep(4L, J - 1L)); cut <- c(cut, grid); coef <- c(coef, .sx_ew("mul", v, as.double(cf[l])))
          lab <- c(lab, paste0(cn[l], " x g(t) (", J, " grid points)"))
        }
      } else for (l in seq_len(q)) {
        W[[length(W) + 1L]] <- X[, l]; type <- c(type, if (g == "linear") 0L else 1L); cut <- c(cut, 0); coef <- c(coef, as.double(cf[l]))
        lab <- c(lab, paste0(cn[l], if (g == "linear") " x t" else " x log(t)"))
      }
    }
  }
  list(W = matrix(unlist(W, use.names = FALSE), n), type = type, cut = cut, coef = coef, label = lab, last = last, error = err)
}
# the terms of all causes, in the layout of sc_sim_tt
.sim_tt_pack <- function(terms, n) {
  nt <- vapply(terms, function(z) if (is.null(z)) 0L else length(z$type), 0L)
  list(nt = sum(nt), cause = rep(seq_along(terms) - 1L, nt), type = unlist(lapply(terms, function(z) z$type)), cut = unlist(lapply(terms, function(z) z$cut)),
       coef = unlist(lapply(terms, function(z) z$coef)), W = do.call(cbind, c(list(matrix(0, n, 0L)), lapply(terms, function(z) z$W))),
       label = lapply(terms, function(z) z$label))
}

# a known term of the linear predictor (offset = ~ expression of the covariates), evaluated as written
.sim_offset <- function(off, data, n, what) {
  if (is.null(off)) return(NULL)
  if (!inherits(off, "formula") || length(off) != 2L) stop(what, ": 'offset' must be a one-sided formula such as ~ log(exposure)", call. = FALSE)
  if (is.null(data)) stop(what, ": 'offset' needs 'data' or 'covariates'", call. = FALSE)
  v <- tryCatch(eval(off[[2L]], data, environment(off)), error = function(e) stop(what, ": 'offset' cannot be evaluated: ", conditionMessage(e), call. = FALSE))
  if (!is.numeric(v) || !length(v) %in% c(1L, n) || anyNA(v) || any(!is.finite(v))) stop(what, ": 'offset' must give one finite number per subject", call. = FALSE)
  matrix(rep_len(as.double(v), n), n, 1L, dimnames = list(NULL, "offset"))
}

# covariates on the shape parameters, as parsurv(anc = ): anc = list(<parameter> = list(formula = ~ z, coef = )), coefficients on the
# estimation scale of parsurv(). The result holds one column per shape parameter: the term added to it for every subject (core product).
.sim_anc <- function(anc, data, n, b, sc, knots, what) {
  if (is.null(anc)) return(NULL)
  ok <- .anc_names(b, sc, knots)
  if (!length(ok)) stop(what, ": 'anc': the ", b, " baseline has no shape parameter", call. = FALSE)
  if (!is.list(anc) || !length(anc) || is.null(names(anc)) || anyDuplicated(names(anc)) || !all(names(anc) %in% ok))
    stop(what, ": 'anc' must be a named list with the elements ", paste(ok, collapse = ", "), call. = FALSE)
  if (is.null(data)) stop(what, ": 'anc' needs 'data' or 'covariates'", call. = FALSE)
  A <- matrix(0, n, length(ok), dimnames = list(NULL, ok))
  for (nm in names(anc)) {
    a <- anc[[nm]]
    if (!is.list(a) || !setequal(names(a), c("formula", "coef")) || !inherits(a$formula, "formula") || length(a$formula) != 2L)
      stop(what, ": 'anc$", nm, "' must be a list with a one-sided 'formula' and 'coef'", call. = FALSE)
    M <- .sim_mm(a$formula, data, n, paste0(what, ": 'anc$", nm, "'"), "")
    if (nrow(M) != n || !ncol(M)) stop(what, ": 'anc$", nm, "' needs at least one covariate with no missing value", call. = FALSE)
    if (!is.numeric(a$coef) || length(a$coef) != ncol(M) || any(!is.finite(a$coef)))
      stop(what, ": 'anc$", nm, "$coef' needs ", ncol(M), " finite values (", paste(colnames(M), collapse = ", "), ")", call. = FALSE)
    A[, nm] <- .sx_linpred(M, a$coef)
  }
  A
}

# the design columns of one specification in the order the core reads them
.sim_X <- function(s) cbind(s$X, s$A)

.sim_spec <- function(sp, data, n, what, tt_ok = FALSE, anc_ok = FALSE, link_ok = FALSE) {
  if (!is.list(sp)) stop(what, " must be a list (baseline, scale, formula, coef, ...)", call. = FALSE)
  known <- c("baseline", "scale", "formula", "coef", "rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates", "offset", if (anc_ok) "anc", if (tt_ok) "tt")
  bad <- setdiff(names(sp), known)
  if (length(bad)) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are ", paste(known, collapse = ", "), call. = FALSE)
  b <- sp$baseline
  if (is.null(b)) b <- "weibull"
  if (!is.character(b) || length(b) != 1L || !b %in% names(.sim_dist)) stop(what, ": 'baseline' must be one of ", paste(names(.sim_dist), collapse = ", "), call. = FALSE)
  sc <- if (is.null(sp$scale)) .sim_default_scale[[b]] else sp$scale
  if (!is.character(sc) || length(sc) != 1L || !sc %in% c("PH", "AFT", "PO", "additive")) stop(what, ": 'scale' must be \"PH\", \"AFT\", \"PO\" or \"additive\"", call. = FALSE)
  link <- match(sc, c("PO", "additive"), nomatch = 0L)
  if (link) {
    if (!link_ok) stop(what, ": scale = \"", sc, "\" is available for the cause-specific hazards of the causes only (not for censoring models, cure, the subdistribution or cumulative incidence scales)", call. = FALSE)
    if (!b %in% c("exponential", "weibull", "gompertz", "rp", "pwexp")) stop(what, ": scale = \"", sc, "\" needs a baseline with a proportional-hazards parametrisation (exponential, weibull, gompertz, rp, pwexp, table or cox)", call. = FALSE)
    if (!is.null(sp[["tt"]])) stop(what, ": 'tt' is a time-varying effect on a proportional hazard and is not offered with scale = \"", sc, "\"", call. = FALSE)
    if (link == 2L && !is.null(sp[["anc"]])) stop(what, ": 'anc' is not offered with scale = \"additive\"", call. = FALSE)
  }
  aft <- as.integer(sc == "AFT")
  tv <- NULL
  if (tt_ok && !is.null(sp[["tt"]])) {
    if (aft) stop(what, ": 'tt' is a time-varying effect on the hazard and needs a proportional-hazards baseline (exponential, weibull, gompertz, rp or pwexp with scale = \"PH\")", call. = FALSE)
    tv <- .sim_tt_parse(sp[["tt"]], data, n, what)
  }
  ok <- link > 0L || switch(b, exponential = TRUE, weibull = TRUE, gompertz = !aft, lognormal = aft == 1L, loglogistic = aft == 1L, gengamma = aft == 1L, rp = !aft, pwexp = !aft)
  if (!ok) stop(what, ": the ", b, " baseline is not available with scale = \"", sc, "\" (", b, " is ", if (b %in% c("gompertz", "rp", "pwexp")) "PH" else "AFT", " only)", call. = FALSE)
  fm <- sp$formula
  X <- matrix(0, n, 0L)
  if (!is.null(fm)) {
    if (!inherits(fm, "formula") || length(fm) != 2L) stop(what, ": 'formula' must be one-sided, for example ~ x1 + x2", call. = FALSE)
    if (is.null(data)) stop(what, ": 'formula' needs 'data' with the covariates", call. = FALSE)
    X <- .sim_mm(fm, data, n, what, "offset")
  }
  p <- ncol(X)
  cf <- sp$coef
  if (!is.null(sp[["theta"]])) {
    if (!is.null(cf)) stop(what, ": with 'theta' the coefficients of 'formula' are the values 2 to ", p + 1L, " of 'theta'; leave 'coef' out", call. = FALSE)
  } else if (p > 0L) {
    if (!is.numeric(cf) || anyNA(cf) || any(!is.finite(cf))) stop(what, ": 'coef' must be finite numbers, one per covariate column (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
    if (!is.null(names(cf))) {
      if (!setequal(names(cf), colnames(X)) || anyDuplicated(names(cf))) stop(what, ": the names of 'coef' (", paste(names(cf), collapse = ", "), ") must be the covariate columns (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
      cf <- cf[colnames(X)]
    } else if (length(cf) != p) stop(what, ": 'coef' needs ", p, " values (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
  } else if (!is.null(cf) && length(cf)) stop(what, ": 'coef' was given but there is no 'formula'", call. = FALSE)
  pos <- function(x, nm) if (!is.numeric(x) || length(x) < 1L || anyNA(x) || any(!is.finite(x)) || any(x <= 0)) stop(what, ": '", nm, "' must be positive numbers", call. = FALSE) else as.double(x)
  fin <- function(x, nm) if (!is.numeric(x) || length(x) < 1L || anyNA(x) || any(!is.finite(x))) stop(what, ": '", nm, "' must be finite numbers", call. = FALSE) else as.double(x)
  one <- function(x, nm) if (length(x) != 1L) stop(what, ": '", nm, "' must be one number", call. = FALSE) else x
  need <- function(nm) if (is.null(sp[[nm]])) stop(what, ": the ", b, " baseline with scale = \"", sc, "\" needs '", nm, "'", call. = FALSE) else sp[[nm]]
  extra <- function(allowed) { g <- setdiff(intersect(names(sp), c("rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates")), allowed)
    if (length(g)) stop(what, ": '", g[1L], "' does not belong to the ", b, " baseline with scale = \"", sc, "\"", call. = FALSE) }
  knots <- numeric(0)
  if (!is.null(sp$theta)) {                                   # estimation scale, as coef() of parsurv()
    extra(c("theta", "knots", "cuts"))
    th <- fin(sp$theta, "theta")
    if (b == "rp") { knots <- fin(need("knots"), "knots"); np <- 1L + p + length(knots) - 1L }
    else if (b == "pwexp") { knots <- pos(need("cuts"), "cuts"); np <- 1L + p + length(knots) }
    else np <- 1L + p + switch(b, exponential = 0L, gengamma = 2L, 1L)
    if (length(th) != np) stop(what, ": 'theta' needs ", np, " values (location, ", p, " coefficient(s), shape parameter(s)) on the estimation scale of parsurv()", call. = FALSE)
    return(.sim_spec_extra(list(dist = .sim_dist[[b]], aft = aft, link = link, X = X, theta = th, knots = as.double(knots), p = p, tt = tv), sp, data, n, b, sc, what))
  }
  if (b == "exponential") {
    extra(if (aft) "location" else "rate")
    u0 <- if (aft) fin(one(need("location"), "location"), "location") else .sx_ew("log", pos(one(need("rate"), "rate"), "rate"))
    shp <- numeric(0)
  } else if (b == "weibull") {
    if (aft) { extra(c("location", "shape")); u0 <- fin(one(need("location"), "location"), "location"); shp <- .sx_ew("log", .sx_ew("div", 1, pos(one(need("shape"), "shape"), "shape"))) }
    else { extra(c("rate", "shape")); u0 <- .sx_ew("log", pos(one(need("rate"), "rate"), "rate")); shp <- .sx_ew("log", pos(one(need("shape"), "shape"), "shape")) }
  } else if (b == "gompertz") {
    extra(c("rate", "shape")); u0 <- .sx_ew("log", pos(one(need("rate"), "rate"), "rate")); shp <- fin(one(need("shape"), "shape"), "shape")
  } else if (b %in% c("lognormal", "loglogistic")) {
    extra(c("location", "shape")); u0 <- fin(one(need("location"), "location"), "location"); shp <- .sx_ew("log", pos(one(need("shape"), "shape"), "shape"))
  } else if (b == "gengamma") {
    extra(c("location", "shape", "Q")); u0 <- fin(one(need("location"), "location"), "location")
    shp <- c(.sx_ew("log", pos(one(need("shape"), "shape"), "shape")), fin(one(need("Q"), "Q"), "Q"))
  } else if (b == "pwexp") {
    extra(c("cuts", "rates")); knots <- pos(need("cuts"), "cuts")
    r <- pos(need("rates"), "rates")
    if (length(r) != length(knots) + 1L) stop(what, ": 'rates' needs one rate per interval (", length(knots) + 1L, " for ", length(knots), " cut point(s))", call. = FALSE)
    u0 <- .sx_ew("log", r[1L]); shp <- if (length(r) > 1L) .sx_ew("log", .sx_ew("div", r[-1L], r[1L])) else numeric(0)
  } else stop(what, ": the ", b, " baseline is given through 'theta' (estimation scale) and 'knots'", call. = FALSE)
  .sim_spec_extra(list(dist = .sim_dist[[b]], aft = aft, link = link, X = X, theta = c(u0, if (p) cf, shp), knots = as.double(knots), p = p, tt = tv), sp, data, n, b, sc, what)
}

# the offset is one more covariate with the coefficient one; the shift columns of 'anc' follow all covariate columns
.sim_spec_extra <- function(r, sp, data, n, b, sc, what) {
  off <- .sim_offset(sp[["offset"]], data, n, what)
  if (!is.null(off)) { r$X <- cbind(r$X, off); r$theta <- append(r$theta, 1, after = 1L + r$p); r$p <- r$p + 1L }
  r$A <- .sim_anc(sp[["anc"]], data, n, b, sc, r$knots, what)
  r
}

.sim_pack <- function(specs, ldx) {
  nm <- length(specs); off <- 0L; xoff <- integer(nm)
  for (j in seq_len(nm)) { xoff[j] <- off; off <- off + specs[[j]]$p + if (is.null(specs[[j]]$A)) 0L else ncol(specs[[j]]$A) }
  list(dist = vapply(specs, function(s) s$dist, 0L), aft = vapply(specs, function(s) s$aft + (if (is.null(s$A)) 0L else 2L) + 4L * (if (is.null(s$link)) 0L else s$link), 0L), p = vapply(specs, function(s) s$p, 0L), xoff = xoff,
       nknots = vapply(specs, function(s) length(s$knots), 0L), knots = unlist(lapply(specs, function(s) s$knots)), theta = unlist(lapply(specs, function(s) s$theta)))
}

# time-varying effects of a spline baseline (stage SIM3, slice 2), as directcif(tvc = ): the covariate acts on the spline coefficients
# gamma1, ..., gamma_{M-1} (M knots). 'coef': one row per covariate column and one column per coefficient; the core receives them
# coefficient by coefficient, in the column order of the covariates.
.sim_tvc_parse <- function(tvc, data, n, M, what) {
  what <- paste0(what, ": 'tvc'")
  if (!is.list(tvc) || is.null(names(tvc)) || length(setdiff(names(tvc), c("formula", "coef"))) || is.null(tvc[["formula"]]))
    stop(what, " must be a list with the elements formula and coef", call. = FALSE)
  fm <- tvc[["formula"]]
  if (!inherits(fm, "formula") || length(fm) != 2L) stop(what, ": 'formula' must be one-sided, for example ~ x1", call. = FALSE)
  if (is.null(data)) stop(what, " needs 'data' or 'covariates'", call. = FALSE)
  X <- .sim_mm(fm, data, n, what, "")
  q <- ncol(X); J <- M - 1L; cf <- tvc[["coef"]]
  if (!q) stop(what, ": the formula has no covariate", call. = FALSE)
  ok <- is.numeric(cf) && !anyNA(cf) && all(is.finite(cf)) && (if (is.matrix(cf)) nrow(cf) == q && ncol(cf) == J else q == 1L && length(cf) == J)
  if (!ok) stop(what, ": 'coef' needs one finite value per covariate column (", paste(colnames(X), collapse = ", "), ") and spline coefficient gamma1, ..., gamma", J, ": a ", q, " x ", J, " matrix", call. = FALSE)
  list(V = X, coef = as.double(cf), label = colnames(X))
}
# the covariates of all causes side by side and the flags (spline coefficient x column) that the core reads
.sim_tvc_pack <- function(cs, n) {
  nb <- vapply(cs, function(z) if (z$bl$baseline == "spline") length(z$bl$knots) else if (z$bl$baseline %in% c("gompertz", "weibull")) 2L else 3L, 0L)
  q <- vapply(cs, function(z) if (is.null(z$tv)) 0L else ncol(z$tv$V), 0L)
  V <- do.call(cbind, c(list(matrix(0, n, 0L)), lapply(cs, function(z) z$tv$V)))
  use <- matrix(0L, sum(nb), ncol(V))
  r0 <- 0L; c0 <- 0L
  for (k in seq_along(cs)) {
    if (q[k]) use[r0 + seq_len(nb[k])[-1L], c0 + seq_len(q[k])] <- 1L
    r0 <- r0 + nb[k]; c0 <- c0 + q[k]
  }
  list(V = V, use = use, label = lapply(cs, function(z) z$tv$label))
}

# ---- models of the cumulative incidence (directcif joint and constrained): natural parameters -> estimation scale of directcif() ----
.sim_cif_baseline <- function(sp, what) {
  b <- if (is.null(sp$baseline)) "gompertz" else sp$baseline
  if (!is.character(b) || length(b) != 1L || !b %in% names(.base_codes)) stop(what, ": 'baseline' must be one of ", paste(names(.base_codes), collapse = ", "), call. = FALSE)
  pos <- function(nm) { x <- sp[[nm]]; if (is.null(x)) stop(what, ": the ", b, " baseline needs '", nm, "'", call. = FALSE)
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x <= 0) stop(what, ": '", nm, "' must be one positive number", call. = FALSE); as.double(x) }
  fin <- function(nm) { x <- sp[[nm]]; if (is.null(x)) stop(what, ": the ", b, " baseline needs '", nm, "'", call. = FALSE)
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) stop(what, ": '", nm, "' must be one finite number", call. = FALSE); as.double(x) }
  prob <- function(nm) { x <- sp[[nm]]; if (is.null(x)) stop(what, ": the ", b, " baseline needs '", nm, "'", call. = FALSE)
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || x >= 1) stop(what, ": '", nm, "' (the plateau) must be one number in (0, 1)", call. = FALSE); as.double(x) }
  allowed <- switch(b, gompertz = c("rho", "tau"), gompertz3 = c("rho", "tau", "zeta"), weibull = c("lambda", "kappa"), mix_weibull = , mix_loglogistic = c("p", "lambda", "kappa"),
                    mix_lognormal = c("p", "mu", "sigma"), logistic3 = c("b", "c", "p"), spline = character(0))
  if (!is.null(sp$theta)) {
    if (length(intersect(names(sp), allowed))) stop(what, ": give either 'theta' (estimation scale) or the natural parameters, not both", call. = FALSE)
    th <- sp$theta
    if (!is.numeric(th) || anyNA(th) || any(!is.finite(th))) stop(what, ": 'theta' must be finite numbers", call. = FALSE)
    kn <- if (b == "spline") sp$knots else NULL
    if (b == "spline" && (!is.numeric(kn) || length(kn) < 3L || anyNA(kn) || is.unsorted(kn, strictly = TRUE))) stop(what, ": the spline baseline needs 'knots' (log-time, increasing, boundary knots first and last, at least three)", call. = FALSE)
    np <- switch(b, gompertz = 2L, weibull = 2L, spline = length(kn), 3L)
    if (length(th) != np) stop(what, ": the ", b, " baseline needs ", np, " value(s) in 'theta'", call. = FALSE)
    return(list(baseline = b, theta = as.double(th), knots = as.double(kn)))
  }
  if (b == "spline") stop(what, ": the spline baseline is given through 'theta' and 'knots'", call. = FALSE)
  bad <- setdiff(intersect(names(sp), c("rho", "tau", "zeta", "lambda", "kappa", "p", "mu", "sigma", "b", "c")), allowed)
  if (length(bad)) stop(what, ": '", bad[1L], "' does not belong to the ", b, " baseline", call. = FALSE)
  th <- switch(b,
    gompertz = c(fin("rho"), .sx_ew("log", pos("tau"))),
    gompertz3 = c(fin("rho"), .sx_ew("log", pos("tau")), fin("zeta")),
    weibull = c(.sx_ew("log", pos("lambda")), .sx_ew("log", pos("kappa"))),
    mix_weibull = , mix_loglogistic = c(.sx_ew("logit", prob("p")), .sx_ew("log", pos("lambda")), .sx_ew("log", pos("kappa"))),
    mix_lognormal = c(.sx_ew("logit", prob("p")), fin("mu"), .sx_ew("log", pos("sigma"))),
    logistic3 = c(.sx_ew("log", pos("b")), fin("c"), .sx_ew("logit", prob("p"))))
  list(baseline = b, theta = th, knots = numeric(0))
}

.sim_cif_link <- function(sp, what) {
  lk <- if (is.null(sp$link)) "PH" else sp$link
  if (identical(lk, "GOR")) stop(what, ": the link \"GOR\" needs its value for generation: give a number (alpha >= 0; 0 is PH, 1 is PO)", call. = FALSE)
  if (is.numeric(lk) && (length(lk) != 1L || is.na(lk) || !is.finite(lk) || lk < 0)) stop(what, ": a numeric link (the value of alpha) must be one number >= 0", call. = FALSE)
  l <- .parse_link(lk)
  l$value
}

.sim_cif_x <- function(fm, data, n, what, coef, nm, element = "") {
  if (is.null(fm)) { if (!is.null(coef) && length(coef)) stop(what, ": '", nm, "coef' was given but there is no formula", call. = FALSE); return(list(X = matrix(0, n, 0L), coef = numeric(0))) }
  if (!inherits(fm, "formula") || length(fm) != 2L) stop(what, ": the formula must be one-sided, for example ~ x1 + x2", call. = FALSE)
  if (is.null(data)) stop(what, ": the formula needs 'data' with the covariates", call. = FALSE)
  X <- .sim_mm(fm, data, n, what, if (nzchar(nm)) "" else element)
  cf <- coef
  if (!is.numeric(cf) || anyNA(cf) || any(!is.finite(cf))) stop(what, ": '", nm, "coef' must be finite numbers, one per covariate column (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
  if (!is.null(names(cf))) {
    if (!setequal(names(cf), colnames(X)) || anyDuplicated(names(cf))) stop(what, ": the names of '", nm, "coef' must be the covariate columns (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
    cf <- cf[colnames(X)]
  } else if (length(cf) != ncol(X)) stop(what, ": '", nm, "coef' needs ", ncol(X), " values (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
  list(X = X, coef = as.double(cf))
}

.sim_surv_cif <- function(cl, n, causes, lab, data, censoring, tau, truth, times, tmax, truth_at, seed, rng, cx = NULL, cens_kinds = NULL, u1 = NULL) {
  K <- length(causes)
  scl <- vapply(causes, function(cz) if (is.null(cz$scale)) "" else as.character(cz$scale)[1L], "")
  constrained <- any(scl == "cif_conditional")
  if (constrained) {
    if (K != 2L || scl[1L] != "cif" || scl[2L] != "cif_conditional") stop("the constrained model is given as two causes: the first with scale = \"cif\" (cause of interest) and the second with scale = \"cif_conditional\" (the competing cause, a time distribution `cond` that carries the remaining mass)", call. = FALSE)
  } else if (any(scl != "cif")) stop("scale = \"cif\" is given to every cause of a joint model of the cumulative incidence (no other scale can be mixed with it)", call. = FALSE)
  fm1 <- causes[[1L]]$formula
  if (!constrained && K > 1L) for (k in 2:K) if (!identical(if (is.null(causes[[k]]$formula)) NULL else deparse(causes[[k]]$formula), if (is.null(fm1)) NULL else deparse(fm1)))
    stop("every cause of a joint model of the cumulative incidence has the same 'formula' (as in directcif(): the covariates are common, the coefficients differ by cause); cause '", lab[k], "' differs", call. = FALSE)
  one <- function(k) {
    sp <- causes[[k]]; what <- paste0("cause '", lab[k], "'")
    known <- c("scale", "baseline", "link", "formula", "coef", "theta", "knots", "rho", "tau", "zeta", "lambda", "kappa", "p", "mu", "sigma", "b", "c", "tvc", "offset")
    bad <- setdiff(names(sp), known)
    if (length(bad)) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; with scale = \"cif\" the elements are ", paste(known, collapse = ", "), call. = FALSE)
    bl <- .sim_cif_baseline(sp, what); al <- .sim_cif_link(sp, what)
    xx <- .sim_cif_x(sp$formula, data, n, what, sp$coef, "", "offset")
    tv <- NULL
    if (!is.null(sp[["tvc"]])) {
      if (constrained) stop(what, ": 'tvc' is a time-varying effect of a spline baseline of the joint model; the constrained model has none", call. = FALSE)
      if (bl$baseline != "spline") stop(what, ": 'tvc' needs baseline = \"spline\": the time-varying effect is the interaction of a covariate with the spline of log time, as in directcif(tvc = )", call. = FALSE)
      tv <- .sim_tvc_parse(sp[["tvc"]], data, n, length(bl$knots), what)
    }
    list(bl = bl, alpha = al, x = xx, tv = tv)
  }
  cs <- lapply(seq_len(if (constrained) 1L else K), one)
  X <- cs[[1L]]$x$X
  # offsets (directcif(cause_offset = )): one column of the common design per cause with an offset, with the coefficient one in that
  # cause and zero in the others
  off_of <- which(vapply(seq_along(cs), function(k) !is.null(causes[[k]][["offset"]]), NA))
  off_cols <- function(d, nr, where) do.call(cbind, c(list(matrix(0, nr, 0L)), lapply(off_of, function(k) .sim_offset(causes[[k]][["offset"]], d, nr, paste0("cause '", lab[k], "'", where)))))
  if (length(off_of)) {
    X <- cbind(X, off_cols(data, n, ""))
    for (k in seq_along(cs)) cs[[k]]$x$coef <- c(cs[[k]]$x$coef, as.double(off_of == k))
  }
  p <- ncol(X)
  th <- unlist(lapply(cs, function(z) c(z$bl$theta, z$x$coef, z$tv$coef)))
  nkn <- vapply(cs, function(z) length(z$bl$knots), 0L)
  # spline baselines go through sc_sim_dcif_tvc (time-varying effects; finite horizon for several causes)
  spl <- !constrained && any(vapply(cs, function(z) z$bl$baseline == "spline", NA))
  horizon <- spl && K > 1L
  if (horizon && !is.finite(tau)) stop("several causes with a spline baseline: every incidence of a spline model tends to 1, so the data are drawn up to a finite study end; give 'tau' (the sum of the incidences at 'tau' must not exceed 1)", call. = FALSE)
  tvl <- .sim_tvc_pack(cs, n)
  W <- V <- matrix(0, n, 0L); fam <- 0L; wfm <- vfm <- NULL
  if (constrained) {
    sp <- causes[[2L]]; what <- paste0("cause '", lab[2L], "'")
    cond <- sp$cond
    if (!is.character(cond) || length(cond) != 1L || !cond %in% names(.cond_codes)) stop(what, ": 'cond' (the time distribution of the competing cause) must be one of ", paste(names(.cond_codes), collapse = ", "), call. = FALSE)
    fam <- unname(.cond_codes[[cond]])
    nat <- switch(cond, logistic = c("rate", "centre"), weibull = , loglogistic = c("lambda", "kappa"), lognormal = c("mu", "sigma"))
    known <- c("scale", "cond", nat, "timing_formula", "timing_coef", "shape_formula", "shape_coef")
    bad <- setdiff(names(sp), known)
    if (length(bad)) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; for cond = \"", cond, "\" the elements are ", paste(known, collapse = ", "), call. = FALSE)
    val <- function(nm, positive) { x <- sp[[nm]]; if (is.null(x)) stop(what, ": cond = \"", cond, "\" needs '", nm, "'", call. = FALSE)
      if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || (positive && x <= 0)) stop(what, ": '", nm, "' must be one ", if (positive) "positive" else "finite", " number", call. = FALSE); as.double(x) }
    gp <- switch(cond, logistic = c(.sx_ew("log", val("rate", TRUE)), val("centre", FALSE)), weibull = , loglogistic = c(.sx_ew("log", val("lambda", TRUE)), .sx_ew("log", val("kappa", TRUE))),
                 lognormal = c(val("mu", FALSE), .sx_ew("log", val("sigma", TRUE))))
    wx <- .sim_cif_x(sp$timing_formula, data, n, what, sp$timing_coef, "timing_"); vx <- .sim_cif_x(sp$shape_formula, data, n, what, sp$shape_coef, "shape_")
    W <- wx$X; V <- vx$X; wfm <- sp$timing_formula; vfm <- sp$shape_formula
    th <- c(th, gp, wx$coef, vx$coef)
    if (cs[[1L]]$bl$baseline %in% c("weibull", "spline")) stop("cause '", lab[1L], "': the constrained model needs a baseline with a plateau (not \"weibull\" or \"spline\")", call. = FALSE)
  }
  has_cens <- !is.null(censoring)
  cspec <- if (has_cens) .sim_spec(censoring, data, n, "the censoring model") else NULL
  pc <- if (has_cens) cspec$p else 0L
  Xc <- if (has_cens && pc > 0L) cspec$X else matrix(0, n, 0L)
  seed <- .resolve_seed(seed, rng)
  KK <- if (constrained) 2L else K
  af <- as.integer(rep(0L, if (constrained) 1L else K)); av <- vapply(cs, function(z) z$alpha, 0)
  bcode <- as.integer(unname(.base_codes[vapply(cs, function(z) z$bl$baseline, "")]))
  kn <- as.double(unlist(lapply(cs, function(z) z$bl$knots)))
  row_text <- function(r, at, rows) paste0("for the covariate values of ", if (is.null(rows)) paste0("row ", r) else paste0("row ", r, " of 'truth_at'"),
    if (!is.null(at) && ncol(at)) paste0(" (", paste(names(at), unlist(at[r, ]), sep = " = ", collapse = ", "), ")") else if (!is.null(data) && is.null(rows) && ncol(data)) paste0(" (", paste(names(data), unlist(data[r, ]), sep = " = ", collapse = ", "), ")") else "")
  bad_msg <- function(r, at = NULL, rows = NULL) stop("the specification is not a probability model: ", row_text(r, at, rows),
    if (horizon) " the incidences of the causes at 'tau' add up to more than 1; shorten 'tau' or lower the spline coefficients" else
      " the plateaus F_k(Inf) of the causes add up to more than 1; lower the plateau (or the coefficients) or use directcif(estimation = \"constrained\") data, which spends the remaining mass on the competing cause", call. = FALSE)
  mono_msg <- function(r, at = NULL, rows = NULL) stop("the specification is not a probability model: ", row_text(r, at, rows),
    " the spline log u(t) does not increase with time, so the cumulative incidence would decrease; change 'theta' or the coefficients of 'tvc'", call. = FALSE)
  tail_args <- list(as.integer(has_cens), as.integer(pc), as.integer(if (has_cens) cspec$dist else 0L), as.integer(if (has_cens) cspec$aft else 0L), as.integer(if (has_cens) length(cspec$knots) else 0L),
        as.double(if (has_cens && length(cspec$knots)) cspec$knots else 0), as.double(if (has_cens) cspec$theta else 0), as.double(if (pc) t(Xc) else 0), as.double(tau),
        as.double(if (is.null(seed)) 0 else seed), as.integer(!.seed_core(seed)), as.integer(!is.null(u1)), as.double(if (is.null(u1)) 0 else u1), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), bad = integer(1L), rc = integer(1L),
        NAOK = TRUE, PACKAGE = "SurvX")
  head_args <- if (spl) list(SX_sim_dcif_tvc, as.integer(n), as.integer(p), as.integer(KK), af, as.double(av), bcode, as.integer(nkn), as.double(kn), as.double(th), as.double(if (p) t(X) else 0),
        as.integer(ncol(tvl$V)), as.double(if (ncol(tvl$V)) t(tvl$V) else 0), as.integer(if (ncol(tvl$V)) t(tvl$use) else 0))
    else list(SX_sim_dcif, as.integer(n), as.integer(p), as.integer(KK), as.integer(constrained), as.integer(fam), as.integer(ncol(W)), as.integer(ncol(V)), af, as.double(av), bcode,
        as.integer(nkn), as.double(if (length(kn)) kn else 0), as.double(th), as.double(if (p) t(X) else 0), as.double(if (ncol(W)) t(W) else 0), as.double(if (ncol(V)) t(V) else 0))
  o <- .with_seed(seed, do.call(".C", c(head_args, tail_args)))
  if (identical(as.integer(o$rc), -3L) && o$bad > 0L) mono_msg(o$bad)
  if (o$bad > 0L) bad_msg(o$bad)
  .sx_rc(o$rc, "simulation of survival data")
  o <- .sim_apply_cx(o, cx)
  d <- data.frame(time = o$time, status = o$cause)
  if (!is.null(data)) d <- cbind(d, data)
  tr <- NULL
  if (truth) {
    fin_t <- o$tlat[is.finite(o$tlat)]
    tm <- if (!is.null(tmax)) tmax else if (is.finite(tau)) tau else if (length(fin_t)) stats::quantile(fin_t, 0.99, names = FALSE) else 1
    if (horizon && (isTRUE(tm > tau) || (is.numeric(times) && length(times) && isTRUE(max(times) > tau)))) stop("several causes with a spline baseline: the model is defined up to 'tau', so 'times' and 'tmax' must not exceed it", call. = FALSE)
    if (!is.numeric(tm) || length(tm) != 1L || !is.finite(tm) || tm <= 0) stop("'tmax' must be one positive number", call. = FALSE)
    if (is.null(times)) times <- .sx_seq(0, tm, 50L)
    if (!is.numeric(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0) || is.unsorted(times)) stop("'times' must be increasing non-negative numbers", call. = FALSE)
    tm <- max(tm, max(times))
    at <- truth_at
    if (is.null(at)) at <- if (is.null(data)) data.frame(row = 1L)[, 0L] else unique(data)
    if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
    nx <- if (ncol(at) == 0L) 1L else nrow(at)
    if (nx > 50L && is.null(truth_at)) stop("'truth_at' is needed: the data have ", nx, " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
    atd <- if (ncol(at)) at else data.frame(.r = 1L)
    mat <- function(fm, ncol_need, what) {
      if (is.null(fm)) return(matrix(0, nx, 0L))
      m <- stats::model.matrix(fm, atd); m <- m[, colnames(m) != "(Intercept)", drop = FALSE]
      if (ncol(m) != ncol_need) stop("'truth_at' does not give the covariate columns of ", what, " (a factor level may be missing)", call. = FALSE)
      m }
    Xt <- cbind(mat(fm1, p - length(off_of), "the model"), if (length(off_of)) off_cols(atd, nx, " (in 'truth_at')")); Wt <- mat(wfm, ncol(W), "'timing_formula'"); Vt <- mat(vfm, ncol(V), "'shape_formula'")
    tau_r <- if (is.finite(tau)) tau else tm
    if (isTRUE(attr(at, "sx_all"))) tau_r <- 0      # internal call for the true risks of many rows: no restricted mean
    m <- length(times)
    TVt <- matrix(0, nx, 0L)
    if (spl) {
      tvt <- .sim_tvc_pack(lapply(seq_len(K), function(k) list(bl = cs[[k]]$bl, tv = if (is.null(causes[[k]][["tvc"]])) NULL else
        .sim_tvc_parse(causes[[k]][["tvc"]], atd, nx, length(cs[[k]]$bl$knots), paste0("cause '", lab[k], "'")))), nx)
      if (!identical(tvt$label, tvl$label)) stop("'truth_at' does not give the covariate columns of 'tvc' (a factor level may be missing)", call. = FALSE)
      TVt <- tvt$V
    }
    truth_args <- function(nn, Xa, Wa, Va, TVa) if (spl) list(as.integer(nn), as.integer(p), as.integer(KK), af, as.double(av), bcode, as.integer(nkn), as.double(kn), as.double(th), as.double(if (p) t(Xa) else 0),
        as.integer(ncol(TVa)), as.double(if (ncol(TVa)) t(TVa) else 0), as.integer(if (ncol(TVa)) t(tvl$use) else 0), as.double(tau))
      else list(as.integer(nn), as.integer(p), as.integer(KK), as.integer(constrained), as.integer(fam), as.integer(ncol(W)), as.integer(ncol(V)), af, as.double(av), bcode,
        as.integer(nkn), as.double(if (length(kn)) kn else 0), as.double(th), as.double(if (p) t(Xa) else 0), as.double(if (ncol(W)) t(Wa) else 0), as.double(if (ncol(V)) t(Va) else 0))
    routine <- if (spl) "SX_sim_dcif_tvc_truth" else "SX_sim_dcif_truth"
    r <- do.call(".C", c(list(.sx_routine(routine)), truth_args(nx, Xt, Wt, Vt, TVt), list(
            as.integer(m), as.double(times), as.double(tau_r), cif = double(nx * m * KK), plateau = double(nx * KK), surv = double(nx * m), rmst = double(nx), bad = integer(1L), rc = integer(1L),
            NAOK = TRUE, PACKAGE = "SurvX")))
    if (identical(as.integer(r$rc), -3L) && r$bad > 0L) mono_msg(r$bad, at = at, rows = TRUE)
    if (r$bad > 0L) bad_msg(r$bad, at = at, rows = TRUE)
    .sx_rc(r$rc, "truth of the simulated data")
    cifa <- aperm(array(r$cif, c(KK, m, nx)), c(3L, 2L, 1L)); dimnames(cifa) <- list(NULL, NULL, lab)
    tr <- list(times = as.double(times), at = at, cif = cifa, plateau = matrix(if (horizon) NA_real_ else r$plateau, nx, KK, byrow = TRUE, dimnames = list(NULL, lab)),
               survival = t(matrix(r$surv, m, nx)), rmst = r$rmst, tau_rmst = tau_r)
    rows <- .sim_pop_rows(d, at, FALSE)
    if (!is.null(rows)) {
      N <- length(rows); idx <- .sim_show_times(m)
      Xp <- X[rows, , drop = FALSE]; Wp <- W[rows, , drop = FALSE]; Vp <- V[rows, , drop = FALSE]      # the design rows used to draw the data
      tr$population <- list(routine = routine, rows = N, K = KK, times = tr$times[idx],
        args = c(truth_args(N, Xp, Wp, Vp, tvl$V[rows, , drop = FALSE]), list(length(idx), as.double(tr$times[idx]), 0)))
    }
  }
  SurvXSim(model_call = cl, data = d, truth = c(tr, list(latent = data.frame(event = o$tlat, censoring = o$clat))),
           settings = list(causes = lab, K = K, n = n, censoring = has_cens || !is.null(cx), mechanisms = cens_kinds, tau = tau, seed = seed, rng = rng, baselines = vapply(cs, function(z) z$bl$baseline, ""),
                           subdistribution = FALSE, plateau = NA_real_, cif_model = if (constrained) "constrained" else "joint",
                           tt = unlist(lapply(seq_along(tvl$label), function(k) if (length(tvl$label[[k]])) paste0(tvl$label[[k]], " x spline of log t", if (K > 1L) paste0(" (cause '", lab[k], "')") else "")))))
}

# ---- covariate specifications (stage SIM2, slice 1): the draws are made by the core (sc_sim_cov), user functions in R ----
.sim_cov <- function(kind, ...) structure(c(list(kind = kind), list(...)), class = "sx_simcov")
.sim_num1 <- function(x, what) if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) stop("'", what, "' must be one finite number", call. = FALSE)

#' Covariate specifications for \code{sim_surv}
#'
#' @description
#' Constructors of the marginal distributions accepted by the argument \code{covariates} of \code{\link{sim_surv}}.
#' \code{sim_normal()}, \code{sim_binary()}, \code{sim_categorical()} and \code{sim_uniform()} are drawn by the core; \code{sim_fixed()}
#' reuses given values.
#'
#' \strong{Use it when} the covariates of simulated data should be drawn from a distribution instead of being supplied as a data frame.
#' \strong{Use something else when} the covariates already exist as data (give them as \code{data} to \code{\link{sim_surv}}) or have a
#' distribution that is not offered here (give a function of \code{n} as the element of \code{covariates}).
#'
#' @param mean,sd mean and standard deviation of the normal distribution (\code{sd > 0}).
#' @param p probability of the value 1 (\code{0 <= p <= 1}); with \code{formula}, the probability when every covariate of the formula is
#'   zero (\code{0 < p < 1}).
#' @param formula for \code{sim_binary()}: a one-sided formula of other covariates of the same list, which makes the value depend on them
#'   through a logistic model, for example the assignment of a treatment in an observational study; \code{NULL} (default) draws it
#'   independently with probability \code{p}.
#' @param coef for \code{sim_binary()} with \code{formula}: the log odds ratios, one per column of its design matrix (without intercept).
#' @param levels the labels of the categories, in the order of their probabilities (at least two); a single whole number \eqn{L \ge 2}{L >= 2}
#'   (at most 1000000) gives the labels \code{"1"}, ..., \code{"L"}. The first level is the reference level of a model (project rule 4).
#' @param prob probabilities of the categories (sum 1); default equal probabilities.
#' @param min,max limits of the uniform distribution (\code{min < max}).
#' @param values the covariate values, one per subject (the length must equal \code{n}): a factor, or logical, character or finite numeric values.
#' @return A specification object (class \code{sx_simcov}) to be placed in the list \code{covariates} of \code{\link{sim_surv}}.
#' @section Details:
#' Covariates are drawn independently, or with a Gaussian copula when \code{cor} is given to \code{\link{sim_surv}} (an extension, project rule 10(c), checked by simulation).
#' The uniform numbers behind every draw come from the random-number source of the core (ADR-008), one seed per subject, so that with
#' \code{rng = "core"} the covariates of the first \eqn{m} subjects do not depend on \code{n}.
#' A binary covariate with a \code{formula} has
#' \deqn{P(A = 1 | z) = expit\{logit(p) + \gamma' z\},}{P(A = 1 | z) = expit(logit(p) + gamma'z),}
#' the logistic model of the probability of treatment of Robins, Hernan and Brumback (2000). Such covariates are drawn after all the others,
#' in the order of the list, each from its own stream, so adding one does not change the values of the other covariates; a formula may use a
#' covariate without a formula and one with a formula that stands earlier in the list. They take no part in \code{cor}: their dependence
#' is the one given by the formula.
#' @section Interpreting the result:
#' A binary covariate takes the values 0 and 1, a categorical one is a factor with the given levels; a normal, uniform or fixed one is numeric.
#' @section Assumptions:
#' Independence between covariates unless \code{cor} is given to \code{sim_surv} or a \code{formula} to \code{sim_binary()}.
#' @section Messages:
#' A parameter outside its range stops with a message that names the covariate. \code{sim_binary()} also stops for \code{coef} without
#' \code{formula}, a formula that is not one-sided, \code{p} of 0 or 1 with a formula, or coefficients that are not finite.
#' @section Works with:
#' \code{\link{sim_surv}} (the only consumer); the data it returns go to every model function of the package.
#' @section Validation:
#' Moments and frequencies against the specification, and the Gaussian-copula correlation, in \code{test-simulate.R}. For the logistic
#' assignment, a logistic regression of 100000 simulated subjects returned the coefficients -0.395, 0.821 and -0.535 for the generating
#' values -0.405, 0.8 and -0.5 (\code{validation/simulate/oracle_sim_separable.R}).
#' @seealso \code{\link{sim_surv}}
#' @references \code{sx_references("sim_covariates")}
#' @examples
#' d <- sim_surv(n = 200, causes = list(baseline = "weibull", rate = 0.2, shape = 1.1,
#'   formula = ~ age + sex, coef = c(0.02, 0.5)),
#'               covariates = list(age = sim_normal(60, 10), sex = sim_binary(0.5)), seed = 1,
#'                 rng = "core")
#' summary(d)
#' @name sim_covariates
#' @export
sim_normal <- function(mean = 0, sd = 1) { .sim_num1(mean, "mean"); .sim_num1(sd, "sd"); if (sd <= 0) stop("'sd' must be positive", call. = FALSE); .sim_cov("normal", a = mean, b = sd) }
#' @rdname sim_covariates
#' @export
sim_binary <- function(p, formula = NULL, coef = NULL) {
  .sx_check_args()
  .sim_num1(p, "p"); if (p < 0 || p > 1) stop("'p' must be a probability in [0, 1]", call. = FALSE)
  if (is.null(formula)) { if (!is.null(coef)) stop("'coef' was given but there is no 'formula'", call. = FALSE); return(.sim_cov("binary", a = p, b = 0)) }
  if (!inherits(formula, "formula") || length(formula) != 2L) stop("'formula' must be one-sided, for example ~ age + sex", call. = FALSE)
  if (p <= 0 || p >= 1) stop("with 'formula', 'p' is the probability of 1 when every covariate of the formula is zero and must be inside (0, 1)", call. = FALSE)
  if (!is.numeric(coef) || !length(coef) || anyNA(coef) || any(!is.finite(coef))) stop("'coef' must be finite log odds ratios, one per column of 'formula'", call. = FALSE)
  .sim_cov("binary", a = p, b = 0, formula = formula, coef = coef)
}
#' @rdname sim_covariates
#' @export
sim_uniform <- function(min = 0, max = 1) { .sim_num1(min, "min"); .sim_num1(max, "max"); if (min >= max) stop("'min' must be below 'max'", call. = FALSE); .sim_cov("uniform", a = min, b = max) }
#' @rdname sim_covariates
#' @export
sim_categorical <- function(levels, prob = NULL) {
  .sx_check_args()
  if (!is.atomic(levels)) stop("'levels' must be at least two distinct labels (or one whole number >= 2)", call. = FALSE)
  if (is.numeric(levels) && length(levels) == 1L && is.finite(levels) && levels >= 2 && levels <= 1e6 && levels == round(levels)) levels <- as.character(seq_len(levels))
  levels <- as.character(levels)
  if (length(levels) < 2L || anyDuplicated(levels) || anyNA(levels)) stop("'levels' must be at least two distinct labels (or one whole number >= 2)", call. = FALSE)
  if (is.null(prob)) prob <- rep(1 / length(levels), length(levels))
  if (!is.numeric(prob) || length(prob) != length(levels) || anyNA(prob) || any(prob < 0) || abs(sum(prob) - 1) > 1e-8) stop("'prob' must be one non-negative number per level, summing to 1", call. = FALSE)
  .sim_cov("categorical", levels = levels, prob = as.double(prob))
}
#' @rdname sim_covariates
#' @export
sim_fixed <- function(values) {
  if (!is.atomic(values) || !length(values) || !is.null(dim(values)) || anyNA(values) || (is.numeric(values) && any(!is.finite(values)))) stop("'values' must be a vector without missing or infinite values, one per subject", call. = FALSE)
  .sim_cov("fixed", values = values)
}

# the data frame of covariates of 'covariates'; seed already resolved (the covariates use stream 1, .seed_plus(seed, 1))
# ---- delayed entry (SIM2 slice 3): left truncation by discarding and redrawing -------------------------------------------------------------------
# Subject i is observed only if its observed time (event, censoring or tau, whichever is first) is later than its entry time e_i, the standard
# left-truncation sampling (Andersen et al. 1993, sec. III.3.1; Klein and Moeschberger 2003, sec. 3.4). Subjects who fail to satisfy it are discarded
# and replaced by new draws until n are observed (decision S2(a) of docs/SIMULATE_DESIGN.md); the entry draws come from the core (sc_sim_censor,
# one stream), the comparison by the core, only the bookkeeping of batches is in R.
.sim_entry_times <- function(entry, covs, m, seed) {
  if (is.function(entry)) {
    v <- if ("data" %in% names(formals(entry))) entry(m, covs) else entry(m)
    if (!is.numeric(v) || length(v) != m || anyNA(v) || any(v < 0)) stop("'entry' (function): it must return ", m, " non-negative entry times without missing values (one per subject)", call. = FALSE)
    return(as.double(v))
  }
  if (identical(entry$kind, "administrative")) stop("'entry': cens_administrative() is a study end, not an entry time; use cens_uniform(), cens_exponential(), cens_weibull(), cens_dependent() or a function of n", call. = FALSE)
  .sim_cens_times(list(entry), covs, m, seed, Inf)$cx
}

.sim_surv_entry <- function(cl, entry, n, causes, data, covariates, cor, censoring, censoring_strata, tau, round, truth, times, tmax, truth_at, seed, rng, cure = NULL, separable = NULL) {
  if (!(inherits(entry, "sx_simcens") || is.function(entry)))
    stop("'entry' must be a mechanism (cens_uniform(), cens_exponential(), cens_weibull(), cens_dependent()) or a function of n (or of n and data) that returns the entry times", call. = FALSE)
  if (!is.null(data)) stop("'entry' is not offered with 'data': discarding subjects whose event precedes their entry changes the covariate distribution of the rows, so the number of rows could no longer be kept; ",
                           "give the covariates to draw as 'covariates' (the discarded subjects are then redrawn)", call. = FALSE)
  if (is.null(covariates) && !is.null(cor)) stop("'cor' is the correlation of the drawn covariates: give 'covariates' too", call. = FALSE)
  if (is.null(n) || !is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n > 1e8 || n != base::round(n)) stop("'entry' needs 'n' (one positive whole number of observed subjects, at most 1e8)", call. = FALSE)
  if (!is.null(covariates) && is.list(covariates) && any(vapply(covariates, function(cv) inherits(cv, "sx_simcov") && identical(cv$kind, "fixed"), NA)))
    stop("'entry' is not offered with sim_fixed() covariates: the subjects are redrawn, so a vector of fixed values has no meaning; use a function of n", call. = FALSE)
  if (isTRUE(truth) && !is.null(covariates) && is.null(truth_at) && is.null(.sim_cov_ref(covariates)))
    stop("'entry' with a covariate given by a function: name the covariate rows of the truth in 'truth_at' (or give truth = FALSE)", call. = FALSE)
  n <- as.integer(n)
  seed <- .resolve_seed(seed, rng)
  sub <- function(k) if (is.null(seed)) NULL else .seed_plus(seed, as.integer(1000L * k))
  # The subjects form one sequence that does not depend on n: blocks of fixed sizes (1000, 2000, 4000, ..., at most 10^6), block b with its own
  # seed. A block is drawn only as far as needed; when that is not enough the same block is drawn further (the generator gives each subject
  # its own stream, so the longer draw starts with the same subjects). The first n observed subjects of the sequence are therefore the same for any n.
  res <- NULL; parts <- list(); ent <- list(); lat <- list(); kept <- list()
  gen <- 0L; acc <- 0L; b <- 1L; size <- 1000L
  more <- function(left, rate, factor) .sx_ew("add", .sx_ew("ceiling", .sx_ew("mul", .sx_ew("div", left, .sx_ew("pmax", rate, 0.01)), factor)), 10)
  m <- as.integer(.sx_ew("pmin", .sx_ew("add", .sx_ew("ceiling", .sx_ew("mul", n, 1.25)), 10), size))
  repeat {
    r <- sim_surv(n = m, causes = causes, covariates = covariates, cor = cor, censoring = censoring, censoring_strata = censoring_strata, cure = cure, tau = tau, round = round,
                  truth = isTRUE(truth) && b == 1L, times = times, tmax = tmax, truth_at = truth_at, seed = sub(b), rng = rng)
    if (b == 1L) res <- r
    d <- r@data
    covs <- d[, setdiff(names(d), c("time", "status")), drop = FALSE]
    e <- .sim_entry_times(entry, covs, m, if (is.null(seed)) NULL else .seed_plus(seed, as.integer(1000L * b + 500L)))
    if (!is.null(round)) { pos <- .sx_cmp("gt", e, 0); if (any(pos)) e[pos] <- .sim_round_times(e[pos], round) }
    keep <- .sx_cmp("gt", d$time, e)
    parts[[b]] <- d; ent[[b]] <- e; lat[[b]] <- r@truth$latent; kept[[b]] <- keep
    seen <- gen + m; got <- acc + sum(keep)
    if (got >= n) break
    if (seen >= 1000L && .sx_cmp("lt", .sx_ew("div", got, seen), 0.001)) stop("'entry': fewer than 0.1% of the subjects are observed (", got, " of ", seen, "); the entry times are too late for the event and censoring times", call. = FALSE)
    rate <- .sx_ew("div", got, seen)
    if (m < size) { m <- as.integer(.sx_ew("pmin", size, .sx_ew("add", m, more(n - got, rate, 1.2)))); next }   # the same block, further
    if (b >= 60L) stop("'entry': fewer than ", n, " subjects were observed after ", seen, " draws; the entry times are too late for the event and censoring times (lower the entry times or give 'tau' and 'censoring' that allow follow-up)", call. = FALSE)
    gen <- seen; acc <- got; b <- b + 1L; size <- as.integer(.sx_ew("pmin", .sx_ew("mul", size, 2), 1e6))
    m <- as.integer(.sx_ew("pmin", size, more(n - acc, rate, 1.1)))
  }
  E <- unlist(ent); K <- unlist(kept)
  last <- which(K)[n]                       # the n-th observed subject; the unobserved before it are the discarded ones
  take <- which(K[seq_len(last)])
  # column-wise assembly (a data frame row subset is slow for large n)
  bind <- function(lst) { nm <- names(lst[[1L]]); out <- lapply(nm, function(v) { x <- if (length(lst) == 1L) lst[[1L]][[v]] else do.call(c, lapply(lst, `[[`, v)); x[take] }); names(out) <- nm; out }
  fac <- function(lst) { for (v in names(lst[[1L]])) if (is.factor(lst[[1L]][[v]])) for (j in seq_along(lst)) lst[[j]][[v]] <- factor(as.character(lst[[j]][[v]]), levels = levels(lst[[1L]][[v]])); lst }
  cols <- bind(fac(parts))
  out <- data.frame(entry = E[take], cols, check.names = FALSE, stringsAsFactors = FALSE)
  L <- as.data.frame(bind(lat), check.names = FALSE)
  res@data <- out
  res@truth$latent <- L
  # truth of the whole population: over covariates drawn without the truncation (a separate sample; the observed rows are a selected one)
  if (isTRUE(truth) && (!is.null(res@truth$population) || !is.null(separable))) {
    free <- sim_surv(n = 20000L, causes = causes, covariates = covariates, cor = cor, cure = cure, tau = res@truth$tau_rmst, separable = separable, times = res@truth$times,
                     tmax = res@truth$tau_rmst, truth_at = truth_at, seed = sub(99L), rng = rng)
    if (!is.null(res@truth$population)) res@truth$population <- free@truth$population
    res@truth$separable <- free@truth$separable
  }
  res@model_call <- cl
  res@settings$n <- n; res@settings$seed <- seed; res@settings$rng <- rng
  res@settings$entry <- if (is.function(entry)) "function" else entry$kind
  res@settings$generated <- last; res@settings$discarded <- last - n
  if (!is.null(res@settings$cure)) res@settings$cure$cured <- sum(is.infinite(L$event))   # of the observed subjects, not of the first block
  res
}

# ---- censoring mechanisms (SIM2 slice 2): the earliest of the independent mechanisms wins ---------------------------------------------------------
.sim_cens <- function(kind, ...) structure(c(list(kind = kind), list(...)), class = "sx_simcens")
.sim_pos1 <- function(x, what) if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x <= 0) stop("'", what, "' must be one positive number", call. = FALSE)
#' Censoring mechanisms for \code{sim_surv}
#'
#' @description
#' Constructors of the mechanisms accepted by the argument \code{censoring} of \code{\link{sim_surv}}: a single mechanism or a list of
#' them, in which the earliest censoring time of a subject wins. All are independent of the event given the covariates.
#'
#' The constructors other than \code{cens_administrative()} also describe the entry time of \code{entry} in \code{\link{sim_surv}} (delayed entry).
#'
#' \strong{Use it when} the observation of simulated data should have a known censoring pattern: a fixed study end, uniform follow-up, an
#' exponential or Weibull dropout, or dropout that depends on covariates. \strong{Use something else when} one parametric censoring model of
#' the family of the causes is enough (give the specification list \code{list(baseline = , rate = , ...)} as \code{censoring}), or when the
#' censoring depends on the unobserved event time itself (not offered); \code{cens_informative()} makes it depend on the frailty of \code{frailty}
#' and is for the study of bias only.
#'
#' @param time the end of the study: every subject is censored at this time (one positive number). Equivalent to, and combined with,
#'   the argument \code{tau} of \code{sim_surv} (the smaller applies), so that the truth refers to the same horizon.
#' @param rate rate of the exponential censoring time (one positive number); for \code{cens_informative()} the baseline hazard multiplier
#'   (\eqn{h_c(t) = rate \cdot shape \cdot t^{shape - 1} z^{strength}}{h_c(t) = rate * shape * t^(shape - 1) * z^strength}).
#' @param shape,scale shape and scale of the Weibull censoring time (\code{cens_informative()} has \code{shape} only), \eqn{S(t) = \exp\{-(t / scale)^{shape}\}}{S(t) = exp(-(t / scale)^shape)}.
#' @param min,max limits of the uniform censoring time (\code{0 <= min < max}).
#' @param formula a one-sided formula of the covariates the censoring depends on, evaluated in the data of \code{sim_surv}.
#' @param coef the coefficients of the formula (one per column of its design matrix, without intercept); left out when they are given in
#'   \code{theta} (all parameters on the estimation scale, as for a cause of \code{sim_surv}).
#' @param baseline the baseline distribution of the censoring time (as the \code{baseline} of a cause: \code{"exponential"}, \code{"weibull"}, ...).
#' @param ... the parameters of that baseline (\code{rate}, \code{shape}, \code{location}, ...), as for a cause of \code{sim_surv}.
#' @return A mechanism object (class \code{sx_simcens}) for the list \code{censoring} of \code{\link{sim_surv}}. A function of \code{n} (or of
#'   \code{n} and \code{data}) that returns \code{n} positive censoring times (\code{Inf} for none) is accepted in its place and is evaluated in R.
#' @section Details:
#' Every mechanism draws one censoring time per subject from the random-number source of the core, with its own stream derived from the seed;
#' the observed time is the smallest of the event time and of the censoring times, and the subject is censored when a censoring time comes
#' first (a tie goes to the event). Independent censoring does not change the true cumulative incidence, survival or restricted mean stored
#' in the result, except that \code{cens_administrative()} lowers the horizon \code{tau} of the restricted mean. The earliest of independent
#' censoring times is the censoring time of the observation (Beyersmann et al. 2012, sec. 2.1.3 and 5.1); a list of mechanisms is an
#' extension of the single model of the book (project rule 10(c)), checked by simulation.
#' @section Interpreting the result:
#' The data have \code{status = 0} for a censored subject. \code{summary()} of the simulated data gives the proportion censored; the latent
#' censoring time (earliest mechanism, before the administrative cut) is in \code{x@truth$latent$censoring}.
#' @section Assumptions:
#' Censoring is independent of the event time given the covariates in every mechanism except \code{cens_informative()}, which is dependent given
#' the frailty by design: Kaplan-Meier and the model functions of the package assume independent censoring, so they are biased on such data (the bias is
#' the point of the mechanism). It needs \code{frailty} with one frailty shared by the causes.
#' @section Messages:
#' A parameter outside its range stops with a message that names the argument; a mechanism that refuses the covariates (a formula that cannot be
#' evaluated, a missing coefficient) names the mechanism by its position in the list; a function that does not return \code{n} positive
#' times stops with the number expected.
#' @section Works with:
#' \code{\link{sim_surv}} (the only consumer); the data it returns go to every model function of the package.
#' @section Validation:
#' Distribution of the draws (Kolmogorov-Smirnov), the minimum of several mechanisms, the observed censoring proportion against its
#' closed form, and the unchanged Kaplan-Meier estimate under independent censoring, in \code{test-simulate.R} and \code{validation/simulate/}.
#' @seealso \code{\link{sim_surv}}, \code{\link{sim_covariates}}
#' @references \code{sx_references("sim_censoring")}
#' @examples
#' d <- sim_surv(n = 300, causes = list(baseline = "weibull", rate = 0.1, shape = 1.2),
#'               censoring = list(cens_uniform(0, 12), cens_exponential(0.05),
#'                 cens_administrative(10)), seed = 1, rng = "core")
#' summary(d)
#' @name sim_censoring
#' @export
cens_administrative <- function(time) { .sim_pos1(time, "time"); .sim_cens("administrative", time = as.double(time)) }
#' @rdname sim_censoring
#' @export
cens_exponential <- function(rate) { .sim_pos1(rate, "rate"); .sim_cens("exponential", rate = as.double(rate)) }
#' @rdname sim_censoring
#' @export
cens_weibull <- function(shape, scale) { .sim_pos1(shape, "shape"); .sim_pos1(scale, "scale"); .sim_cens("weibull", shape = as.double(shape), scale = as.double(scale)) }
#' @rdname sim_censoring
#' @export
cens_uniform <- function(min = 0, max) {
  .sx_check_args()
  if (!is.numeric(min) || length(min) != 1L || is.na(min) || !is.finite(min) || min < 0) stop("'min' must be one number, zero or more", call. = FALSE)
  if (!is.numeric(max) || length(max) != 1L || is.na(max) || !is.finite(max) || max <= min) stop("'max' must be one number above 'min'", call. = FALSE)
  .sim_cens("uniform", min = as.double(min), max = as.double(max))
}
#' @rdname sim_censoring
#' @param strength for \code{cens_informative()}: the power of the frailty in the censoring hazard (default 1; 0 gives independent censoring).
#' @export
cens_informative <- function(rate, shape = 1, strength = 1) {
  .sx_check_args()
  .sim_pos1(rate, "rate"); .sim_pos1(shape, "shape")
  if (!is.numeric(strength) || length(strength) != 1L || is.na(strength) || !is.finite(strength)) stop("'strength' must be one finite number", call. = FALSE)
  .sim_cens("informative", rate = as.double(rate), shape = as.double(shape), strength = as.double(strength))
}
#' @rdname sim_censoring
#' @export
cens_dependent <- function(formula, coef = NULL, baseline = "exponential", ...) {
  .sx_check_args()
  if (!inherits(formula, "formula") || length(formula) != 2L) stop("'formula' must be one-sided, for example ~ x1 + x2", call. = FALSE)
  if (!is.character(baseline) || length(baseline) != 1L || !baseline %in% names(.sim_dist)) stop("'baseline' must be one of ", paste(names(.sim_dist), collapse = ", "), call. = FALSE)
  if (!is.null(list(...)$theta)) {
    if (!is.null(coef)) stop("with 'theta' the coefficients of 'formula' are part of 'theta'; leave 'coef' out", call. = FALSE)
  } else if (!is.numeric(coef) || !length(coef) || anyNA(coef) || any(!is.finite(coef))) stop("'coef' must be finite numbers, one per column of 'formula'", call. = FALSE)
  .sim_cens("dependent", spec = c(list(baseline = baseline, formula = formula, coef = coef), list(...)))
}

# NULL when 'censoring' is absent or the single-model list of SIM1; otherwise a list of mechanisms (objects of the constructors or functions of n)
.sim_cens_parse <- function(censoring) {
  if (is.null(censoring)) return(NULL)
  if (inherits(censoring, "sx_simcens") || is.function(censoring)) return(list(censoring))
  if (!is.list(censoring)) stop("'censoring' must be a list (baseline, rate, ... as for a cause), a mechanism (cens_exponential(), ...), a function of n, or a list of them", call. = FALSE)
  if (length(censoring) && all(vapply(censoring, function(m) inherits(m, "sx_simcens") || is.function(m), NA))) return(unname(censoring))
  if (length(censoring) && any(vapply(censoring, function(m) inherits(m, "sx_simcens") || is.function(m), NA)))
    stop("'censoring' mixes mechanisms with other elements: give either one specification list (baseline, rate, ...) or a list of mechanisms", call. = FALSE)
  NULL
}

# the parametric specification of one censoring mechanism (not administrative, not uniform)
.sim_cens_spec <- function(m, data, n, what) {
  sp <- switch(m$kind, exponential = list(baseline = "exponential", rate = m$rate),
               weibull = list(baseline = "weibull", rate = .sx_ew("pow", m$scale, -m$shape), shape = m$shape),
               informative = if (!".sx_logz" %in% names(data)) stop(what, ": cens_informative() needs 'frailty' shared by the causes", call. = FALSE) else
                 list(baseline = "weibull", rate = m$rate, shape = m$shape, formula = ~.sx_logz, coef = m$strength), m$spec)
  .sim_spec(sp, data, n, what)
}

# times of the mechanisms: list(tau = administrative cut, cx = earliest censoring time of the other mechanisms (Inf when none), kinds)
.sim_cens_times <- function(mech, data, n, seed, tau) {
  kinds <- character(length(mech)); cx <- NULL
  for (j in seq_along(mech)) {
    m <- mech[[j]]
    if (is.function(m)) {
      kinds[j] <- "function"
      v <- if ("data" %in% names(formals(m))) m(n, data) else m(n)
      if (!is.numeric(v) || length(v) != n || anyNA(v) || any(v <= 0)) stop("censoring mechanism ", j, " (function): it must return ", n, " positive times without missing values (Inf for no censoring)", call. = FALSE)
      v <- as.double(v)
    } else if (m$kind == "administrative") {
      kinds[j] <- paste0("administrative at ", format(m$time)); tau <- .sx_ew("pmin", tau, m$time); next
    } else {
      kinds[j] <- m$kind
      cs <- .seed_plus(seed, 100L + j)
      if (m$kind == "uniform") {
        r <- .with_seed(cs, .C(SX_sim_censor, as.integer(n), 1L, 0L, 0L, 0L, 0L, 0L, 0L, 0, 0, 0, m$min, m$max, as.double(cs), as.integer(!.seed_core(cs)), as.integer(!is.null(cx)), as.double(if (is.null(cx)) 0 else cx), out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
      } else {
        what <- paste0("censoring mechanism ", j, " (", m$kind, ")")
        spec <- .sim_cens_spec(m, data, n, what)
        pk <- .sim_pack(list(spec), 0L)
        Xc <- spec$X; ld <- ncol(Xc)
        r <- .with_seed(cs, .C(SX_sim_censor, as.integer(n), 0L, as.integer(ld), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, as.double(if (length(pk$knots)) pk$knots else 0), as.double(pk$theta),
                               as.double(if (ld) t(Xc) else 0), 0, 0, as.double(cs), as.integer(!.seed_core(cs)), as.integer(!is.null(cx)), as.double(if (is.null(cx)) 0 else cx), out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
      }
      if (identical(as.integer(r$rc), -2L)) stop("censoring mechanism ", j, " (", m$kind, ") was refused: check its parameters and covariates", call. = FALSE)
      .sx_rc(r$rc, "draw of censoring times")
      v <- r$out
    }
    cx <- if (is.null(cx) || is.function(m)) { if (is.null(cx)) v else .sx_ew("pmin", cx, v) } else v      # core mechanisms already hold the earliest so far
  }
  list(tau = tau, cx = cx, kinds = kinds)
}

# censoring groups (SIM2 slice 3b): the group of each subject is the value of the one-sided formula 'strata' in the data; 'censoring' is a named list
# with the mechanisms of each group (one mechanism, a list of them, or NULL for none). Each group draws its own times from its own streams with the
# mechanisms of .sim_cens_times (core); a group-specific cens_administrative() censors the subjects of the group at that time (the horizon 'tau' of the
# truth is the one of the call). R only splits and reassembles the rows (layout).
.sim_cens_groups <- function(censoring, strata, data, n, seed, tau) {
  if (!inherits(strata, "formula") || length(strata) != 2L) stop("'censoring_strata' must be a one-sided formula such as ~ group (evaluated in the covariates)", call. = FALSE)
  if (is.null(data)) stop("'censoring_strata' needs covariates: give 'data' or 'covariates' that contain the grouping variable", call. = FALSE)
  g <- tryCatch(eval(strata[[2L]], data, environment(strata)), error = function(e) stop("'censoring_strata': ", conditionMessage(e), call. = FALSE))
  if (length(g) != n || anyNA(g)) stop("'censoring_strata' must give one non-missing group per subject", call. = FALSE)
  lev <- if (is.factor(g)) levels(droplevels(g)) else as.character(sort(unique(g)))
  g <- as.character(g)
  if (length(lev) > 100L) stop("'censoring_strata' has ", length(lev), " groups; at most 100", call. = FALSE)
  if (!is.list(censoring) || is.null(names(censoring)) || any(!nzchar(names(censoring))) || anyDuplicated(names(censoring)))
    stop("with 'censoring_strata', 'censoring' must be a named list with distinct names, one per group: ", paste(lev, collapse = ", "), call. = FALSE)
  if (length(miss <- setdiff(lev, names(censoring)))) stop("'censoring' has no entry for the group(s): ", paste(miss, collapse = ", "), call. = FALSE)
  if (length(extra <- setdiff(names(censoring), lev))) warning("'censoring' has entries for groups that do not occur: ", paste(extra, collapse = ", "), call. = FALSE)
  cx <- rep(Inf, n); kinds <- character(0)
  for (k in seq_along(lev)) {
    idx <- which(g == lev[k])
    mk <- censoring[[lev[k]]]
    if (is.null(mk)) { kinds <- c(kinds, paste0(lev[k], ": none")); next }
    mech <- .sim_cens_parse(mk)
    if (is.null(mech)) mech <- list(.sim_cens("model", spec = mk))      # one parametric specification list
    cr <- .sim_cens_times(mech, data[idx, , drop = FALSE], length(idx), if (is.null(seed)) NULL else .seed_plus(seed, as.integer(7000L + 1000L * k)), Inf)
    v <- if (is.null(cr$cx)) rep(Inf, length(idx)) else cr$cx
    if (is.finite(cr$tau)) v <- .sx_ew("pmin", v, cr$tau)
    cx[idx] <- v
    kinds <- c(kinds, paste0(lev[k], ": ", paste(cr$kinds, collapse = " + ")))
  }
  list(tau = tau, cx = if (all(is.infinite(cx))) NULL else cx, kinds = kinds)
}

# the observation of the event process under the extra censoring times cx: censored at cx where cx is before the observed time
.sim_apply_cx <- function(o, cx) {
  if (is.null(cx)) return(o)
  r <- .C(SX_sim_apply_censor, length(cx), as.double(cx), time = as.double(o$time), cause = as.integer(o$cause), clat = as.double(o$clat), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "application of censoring times")
  o$time <- r$time; o$cause <- r$cause; o$clat <- r$clat
  o
}

.sim_covariates <- function(covariates, cor, n, seed, rng) {
  if (!is.list(covariates) || !length(covariates) || is.null(names(covariates)) || any(!nzchar(names(covariates))) || anyDuplicated(names(covariates)))
    stop("'covariates' must be a named list with distinct names, each a specification (sim_normal(), sim_binary(), sim_categorical(), sim_uniform(), sim_fixed()) or a function of n", call. = FALSE)
  nm <- names(covariates)
  kind <- vapply(covariates, function(cv) if (inherits(cv, "sx_simcov")) cv$kind else if (is.function(cv)) "function" else NA_character_, "")
  if (anyNA(kind)) stop("covariate '", nm[is.na(kind)][1L], "': give a specification (sim_normal(), ...) or a function of n", call. = FALSE)
  dep <- vapply(covariates, function(cv) inherits(cv, "sx_simcov") && !is.null(cv$formula), NA)
  core <- kind %in% c("normal", "binary", "categorical", "uniform") & !dep
  out <- vector("list", length(nm)); names(out) <- nm
  if (any(core)) {
    idx <- which(core); p <- length(idx)
    type <- as.integer(c(normal = 0L, binary = 1L, categorical = 2L, uniform = 3L)[kind[idx]])
    a <- vapply(idx, function(j) if (kind[j] == "categorical") 0 else covariates[[j]]$a, 0)
    b <- vapply(idx, function(j) if (kind[j] == "categorical") 0 else covariates[[j]]$b, 0)
    nlev <- vapply(idx, function(j) if (kind[j] == "categorical") length(covariates[[j]]$levels) else 0L, 0L)
    prob <- unlist(lapply(idx, function(j) if (kind[j] == "categorical") covariates[[j]]$prob else NULL))
    if (is.null(prob)) prob <- 0
    R <- NULL
    if (!is.null(cor)) {
      if (is.numeric(cor) && !is.matrix(cor) && length(cor) == 1L && !(is.finite(cor) && abs(cor) < 1)) stop("'cor' must be a correlation above -1 and below 1", call. = FALSE)
      if (is.numeric(cor) && length(cor) == 1L) { rho <- cor; cor <- matrix(rho, p, p); diag(cor) <- 1 }
      if (!is.matrix(cor) || !is.numeric(cor) || nrow(cor) != p || ncol(cor) != p)
        stop("'cor' must be one correlation, or a ", p, " x ", p, " matrix over the drawn covariates (", paste(nm[idx], collapse = ", "), ")", call. = FALSE)
      if (!is.null(rownames(cor)) && !is.null(colnames(cor))) {
        if (!setequal(rownames(cor), nm[idx]) || !identical(rownames(cor), colnames(cor))) stop("the row and column names of 'cor' must be the drawn covariates: ", paste(nm[idx], collapse = ", "), call. = FALSE)
        cor <- cor[nm[idx], nm[idx], drop = FALSE]
      }
      R <- as.double(t(cor))
    } else if (!is.null(cor)) stop("'cor' must be NULL, a number or a matrix", call. = FALSE)
    cs <- .seed_plus(seed, 1L)
    r <- .with_seed(cs, .C(SX_sim_cov, as.integer(n), as.integer(p), type, as.double(a), as.double(b), as.integer(nlev), as.double(prob), as.integer(!is.null(R)),
                           as.double(if (is.null(R)) 0 else R), as.double(if (is.null(cs)) 0 else cs), as.integer(!.seed_core(cs)), x = double(n * p), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
    if (identical(as.integer(r$rc), -2L)) stop("the covariate specification was refused: check the parameters of ", paste(nm[idx], collapse = ", "), " and that 'cor' is a symmetric positive definite correlation matrix with unit diagonal", call. = FALSE)
    .sx_rc(r$rc, "draw of covariates")
    M <- matrix(r$x, n, p, byrow = TRUE)
    for (q in seq_len(p)) {
      j <- idx[q]
      out[[j]] <- if (kind[j] == "categorical") structure(as.integer(M[, q]), levels = covariates[[j]]$levels, class = "factor") else M[, q]
    }
  } else if (!is.null(cor)) stop("'cor' needs at least one covariate drawn by the package (sim_normal(), sim_binary(), sim_categorical(), sim_uniform())", call. = FALSE)
  for (j in which(!core & !dep)) {
    v <- if (kind[j] == "fixed") covariates[[j]]$values else covariates[[j]](n)
    if (!is.atomic(v) || length(v) != n || anyNA(v)) stop("covariate '", nm[j], "': ", if (kind[j] == "fixed") "'values'" else "the function", " must give ", n, " values without missing values (one per subject)", call. = FALSE)
    out[[j]] <- v
  }
  # covariates drawn from a logistic model of the others (treatment assignment), after all the others and in the order given (core)
  for (j in which(dep)) {
    cv <- covariates[[j]]; what <- paste0("covariate '", nm[j], "'")
    have <- nm[!vapply(out, is.null, NA)]
    if (length(miss <- setdiff(all.vars(cv$formula), have))) stop(what, ": 'formula' may use the covariates without a formula and those with one listed before it; not available: ", paste(miss, collapse = ", "), call. = FALSE)
    zx <- .sim_cif_x(cv$formula, as.data.frame(out[have], stringsAsFactors = FALSE, check.names = FALSE), n, what, cv$coef, "")
    q <- ncol(zx$X); cs <- .seed_plus(seed, 400L + j)
    r <- .with_seed(cs, .C(SX_sim_binary_logit, as.integer(n), as.integer(q), as.double(if (q) t(zx$X) else 0), as.double(.sx_ew("logit", cv$a)), as.double(if (q) zx$coef else 0),
                           as.double(if (is.null(cs)) 0 else cs), as.integer(!.seed_core(cs)), out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
    .sx_rc(r$rc, "draw of covariates")
    out[[j]] <- r$out
  }
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

# reference row of the truth for drawn covariates: mean, 0, first level, midpoint (NULL when a fixed or user covariate is present)
.sim_cov_ref <- function(covariates) {
  if (!all(vapply(covariates, function(cv) inherits(cv, "sx_simcov") && cv$kind != "fixed", NA))) return(NULL)
  r <- lapply(covariates, function(cv) switch(cv$kind, normal = cv$a, binary = 0, uniform = .sx_ew("div", .sx_ew("add", cv$a, cv$b), 2), categorical = factor(cv$levels[1L], levels = cv$levels)))
  as.data.frame(r, stringsAsFactors = FALSE, check.names = FALSE)
}

# tied times: round = list(step = , digits = ); step: ceiling(t / step) * step (a time never becomes 0), digits: round(t, digits), a time that
# rounds to 0 becomes the smallest unit 10^-digits; all arithmetic by the core
.sim_tie_times <- function(time, rd, tau) {
  time <- .sim_round_times(time, rd)
  if (is.finite(tau)) time <- .sx_ew("pmin", time, tau)
  time
}
.sim_round_times <- function(time, rd) {
  if (!is.list(rd) || !length(rd) || !all(names(rd) %in% c("step", "digits")) || length(names(rd)) != length(rd)) stop("'round' must be list(step = ) or list(digits = )", call. = FALSE)
  if (length(rd) != 1L) stop("'round' takes one of 'step' and 'digits'", call. = FALSE)
  v <- rd[[1L]]
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("'round$", names(rd), "' must be one finite number", call. = FALSE)
  fin <- is.finite(time)
  if (!is.null(rd$step)) {
    if (v <= 0) stop("'round$step' must be positive", call. = FALSE)
    time[fin] <- .sx_ew("mul", .sx_ew("ceiling", .sx_ew("div", time[fin], v)), v)
  } else {
    if (v < 0 || v != round(v) || v > 15) stop("'round$digits' must be a whole number from 0 to 15", call. = FALSE)
    time[fin] <- .sx_ew("pmax", .sx_ew("round_digits", time[fin], v), .sx_ew("pow", 10, -v))
  }
  time
}

#' Simulate survival or competing-risks data with a known truth
#'
#' @description
#' Draws a data set of times and causes from cause-specific hazards of the parametric families of \code{\link{parsurv}}, or from a model of
#' the subdistribution hazard or of the cumulative incidence, or from logistic hazards in discrete time, with censoring and optionally delayed
#' entry, clusters with a frailty or a cured fraction, and returns it together with the true cumulative incidence, survival and restricted mean
#' of the generating model and, on request, the true separable effects of a treatment. In discrete time the covariates may change over follow-up.
#' One event type is the case of one cause.
#'
#' \strong{Use it when} data with a known truth are needed to check a model of the package, to study bias, coverage or power, or to build a
#' reproducible example: cause-specific hazards, a proportional subdistribution hazard (Fine and Gray model), a direct model of the
#' cumulative incidence (\code{\link{directcif}}, joint or constrained, links PH, PO and generalized odds rate) or competing events in
#' discrete time (the data structure of \code{\link{separable_effects}}).
#' \strong{Use something else when} the data should come from a model that is not one of these (see the sections below), when power for a planned
#' trial is wanted (\code{\link{power_surv}} with \code{method = "simulation"}), or when new data should come
#' from a model already fitted (\code{\link{simulate_fit}}).
#'
#' @param n number of subjects, at most 1e8. Omit it when \code{data} is given (then \code{n = nrow(data)}).
#' @param causes the event processes. Besides the elements listed below, a cause may have \code{offset} (a one-sided formula: a known term of
#'   the linear predictor with coefficient one; with \code{scale = "cif"} as \code{directcif(cause_offset = )}), \code{anc} (cause-specific
#'   hazards: covariates on the shape parameters as \code{parsurv(anc = )}, \code{anc = list(shape = list(formula = ~ z, coef = 0.3))},
#'   coefficients on the estimation scale of \code{parsurv()}) and \code{strata} with \code{by} (a baseline by stratum:
#'   \code{strata = ~ g, by = list(a = list(rate = 1), b = list(rate = 2))}, each element replacing parameters of the cause; not with
#'   \code{entry}, \code{target}, \code{separable}, \code{time_covariates} or discrete time, and without the population truth). The event
#'   processes are given as: one list, or a named list of lists for several causes (the names label the causes; the codes are
#'   1, 2, ... in the order given). Each list has the elements \code{baseline} (\code{"exponential"}, \code{"weibull"} (default),
#'   \code{"gompertz"}, \code{"lognormal"}, \code{"loglogistic"}, \code{"gengamma"}, \code{"rp"}, \code{"pwexp"}), \code{scale} (\code{"PH"},
#'   \code{"AFT"}, \code{"PO"} or \code{"additive"}; default PH for the exponential, Weibull, Gompertz, \code{rp} and \code{pwexp}, AFT for the others), \code{formula}
#'   (one-sided, over the columns of \code{data}, written out: a dot and \code{offset()} are refused), \code{coef} (one value per covariate column, named or in order), and the baseline
#'   parameters on their natural scale: \code{rate} (PH: the baseline hazard multiplier, \eqn{H(t) = rate \cdot t^{shape}} for the Weibull),
#'   \code{shape} (Weibull PH: \eqn{\kappa}{kappa}; Weibull AFT: \eqn{\kappa = 1/\sigma}{kappa = 1/sigma}, the shape of the hazard; Gompertz: the rate
#'   of change of the hazard, any sign; log-normal, log-logistic and generalised gamma: \eqn{\sigma}{sigma}), \code{location} (AFT: the
#'   intercept of log time), \code{Q} (generalised gamma), \code{cuts} and \code{rates} (piecewise exponential: the cut points and one rate
#'   per interval). \code{scale = "PO"} and \code{"additive"} (cause-specific hazards; baselines exponential, Weibull, Gompertz, \code{rp},
#'   \code{pwexp}, \code{table} or \code{cox}, whose parameters describe the baseline at covariates zero): proportional odds,
#'   \eqn{\{1 - S_k(t \mid x)\} / S_k(t \mid x) = e^{\beta^\top x} (e^{H_{k0}(t)} - 1)}{(1 - S_k) / S_k = exp(beta'x) (exp(H_k0(t)) - 1)} with
#'   \eqn{S_k = \exp(-H_k)}{S_k = exp(-H_k)}, and additive hazards, \eqn{h_k(t \mid x) = h_{k0}(t) + \beta^\top x}{h_k(t | x) = h_k0(t) + beta'x}, which
#'   must not be negative for any row. Not offered with \code{frailty}, \code{tt}, \code{cure}, \code{separable}, \code{time_covariates} or
#'   \code{target$events}; \code{anc} with \code{"PO"} only. Two further baselines are hazards that are constant between given times (the piecewise exponential built from them):
#'   \code{baseline = "table"} with \code{times} and \code{cumhaz} (the cumulative hazard at those times, both increasing; linear in between,
#'   from 0 at time 0), and \code{baseline = "cox"} with \code{fit}, a model of \code{\link{cox}} or \code{\link{csc}} (then with \code{cause}),
#'   whose baseline cumulative hazard at covariates zero is taken at its failure times (Breslow 1974), with \code{stratum} for a stratified fit.
#'   \code{baseline = "user"} with one of \code{hazard} or \code{cumhaz}, a vectorised function of time (covariates act through
#'   \code{formula}, \code{coef} and \code{tt}), and \code{grid}, increasing times that cover the study. \code{hazard} may instead be a function
#'   \code{(t, x)} of times and of one row of the covariates (a hazard that does not separate into a baseline and effects): then every cause
#'   is of this form or a function of time, with \code{baseline}, \code{hazard} and \code{grid} only, the options are \code{data} or \code{covariates},
#'   \code{censoring}, \code{tau} and the truth, and the function is evaluated for every subject. For the baselines: the function is evaluated by R on the grid
#'   and the hazard of each interval is constant (its mean over the interval for \code{hazard}, three-point Gauss rule; the increase of \code{cumhaz}
#'   divided by the length). The largest difference of the baseline survival at the middle of the intervals from that of the function is printed.
#'   In \code{tt}, \code{g} may also be a vectorised function of time with \code{grid}: \eqn{g} is linear between the grid times and constant
#'   outside them; the largest difference at the middle of the intervals is printed.
#'   Only the baseline is taken from the fit: \code{formula} and \code{coef} state the effects as for every baseline (\code{coef = coef(fit)}
#'   repeats the fitted ones). Nothing is known after the last time, so \code{tau} (or administrative censoring) must not exceed it.
#'   \code{scale = "subdistribution"} (first cause only, with exactly two causes) makes the subdistribution hazard of that
#'   cause proportional, as in the Fine and Gray model: \code{plateau} is the limit \eqn{p_0 \in (0, 1)}{p0 in (0, 1)} of the baseline
#'   cumulative incidence, \code{formula} and \code{coef} are the subdistribution covariates and coefficients, and the remaining elements
#'   (\code{baseline}, \code{rate}, \code{shape}, ...) define the baseline distribution G of the time to this cause, a proper distribution
#'   without covariates; the second cause is the competing cause, with its own cause-specific specification (its time given that it
#'   happens has the distribution of that specification). \code{scale = "cif"} (every cause) generates from a joint model of the cumulative
#'   incidence as fitted by \code{directcif(estimation = "joint")}: \code{baseline} (\code{"gompertz"} (default), \code{"gompertz3"},
#'   \code{"weibull"}, \code{"mix_weibull"}, \code{"mix_loglogistic"}, \code{"mix_lognormal"}, \code{"logistic3"}, \code{"spline"}), its
#'   natural parameters (\code{rho}, \code{tau}, \code{zeta}, \code{lambda}, \code{kappa}, \code{p} (the plateau of the baseline), \code{mu},
#'   \code{sigma}, \code{b}, \code{c}; the spline is given by \code{theta} and \code{knots}), \code{link} (\code{"PH"}, \code{"PO"} or a number
#'   \eqn{\alpha \ge 0}{alpha >= 0}; \code{"GOR"} needs its value), and \code{formula} (the same for every cause) with one \code{coef} per cause.
#'   \code{scale = "cif"} for the first cause and \code{scale = "cif_conditional"} for the second generate from the constrained model: the first
#'   cause as above (a baseline with a plateau: not \code{"weibull"} or \code{"spline"}), the second with \code{cond} (\code{"logistic"},
#'   \code{"weibull"}, \code{"loglogistic"}, \code{"lognormal"}), the parameters of that distribution (\code{rate} and \code{centre};
#'   \code{lambda} and \code{kappa}; \code{mu} and \code{sigma}) and optionally \code{timing_formula}, \code{timing_coef},
#'   \code{shape_formula}, \code{shape_coef} (covariates of the location and of the shape of that distribution, as \code{timing} and
#'   \code{shape} of \code{\link{directcif}}). Instead of these, \code{theta} gives the whole parameter vector on the estimation scale of \code{\link{parsurv}}
#'   (location, coefficients, shape parameters), and for \code{"rp"} \code{knots} (on the log-time scale) are required. The coefficients of
#'   \code{formula} are then part of \code{theta} and \code{coef} is left out.
#'   With the proportional-hazards scale a cause may also have \code{tt}, a time-varying effect on its hazard: a list with \code{formula}
#'   (one-sided, over the covariates), \code{g} (\code{"linear"}: the log hazard ratio changes in proportion to \eqn{t}; \code{"log"}: to
#'   \eqn{\log t}{log t}; \code{"step"}: it is constant between the times of \code{cuts}) and \code{coef}; or a list of such lists. The effect
#'   is added to that of \code{formula} and \code{coef} of the cause. For \code{"linear"} and \code{"log"}, \code{coef} has one value per covariate
#'   column. For \code{"step"}, \code{cuts} holds increasing positive times and \code{coef} is a matrix with one row per covariate column and one
#'   column per interval after a cut (a vector when there is one covariate column or one cut): the departure of the log hazard ratio in that
#'   interval from its value before the first cut. With \code{scale = "subdistribution"}, \code{tt} may be given to the first cause (any
#'   baseline G) and acts on its subdistribution hazard. \code{tt} is not offered with \code{cure} or with the scales \code{"cif"} and
#'   \code{"cif_conditional"}. A cause with \code{scale = "cif"} and \code{baseline = "spline"} may instead have \code{tvc}, a time-varying
#'   effect as in \code{directcif(tvc = )}: a list with \code{formula} (one-sided) and \code{coef}, a matrix with one row per covariate column
#'   and one column per spline coefficient \eqn{\gamma_1, \ldots, \gamma_{M-1}}{gamma1, ..., gamma(M-1)} of the \eqn{M} knots (a vector when
#'   there is one covariate column). When there are several causes and one of them has a spline baseline, a finite \code{tau} is required.
#'   \code{scale = "discrete"} (given to exactly two causes: the first is the event of interest, the second the competing event) generates in
#'   discrete time: \code{breaks} (increasing, starting at 0: interval \eqn{j} is \eqn{(b_j, b_{j+1}]}{(b[j], b[j+1]]}; the same for both causes,
#'   it may be left out of the second), \code{intercept} (the log odds of the hazard when every covariate is zero: one number, or one per
#'   interval) and optionally \code{formula} (one-sided, over the covariates) with \code{coef} (the log odds ratios: one value per covariate
#'   column, or a matrix with one row per column and one column per interval). The two causes may have different formulas. Not offered with
#'   \code{entry}, \code{round}, \code{interval}, \code{cluster}, \code{frailty} or \code{cure}.
#' @param censoring \code{NULL} (no random censoring), one mechanism of \code{\link{sim_censoring}} (\code{cens_exponential()},
#'   \code{cens_weibull()}, \code{cens_uniform()}, \code{cens_administrative()}, \code{cens_dependent()}), a function of \code{n} (or of \code{n}
#'   and \code{data}) that returns \code{n} positive censoring times (evaluated in R), or a list of them: the earliest time of a subject wins. As
#'   before, one specification list in the form of a cause (\code{baseline}, \code{rate}, \code{formula}, \code{coef}, ...) is one parametric
#'   censoring model. All are independent of the event given the covariates, except \code{cens_informative()} (see \code{frailty}).
#'   With \code{scale = "discrete"}, censoring may also be a hazard in discrete time, \code{list(scale = "discrete", intercept = , formula = ,
#'   coef = )} as for a cause: in every interval it comes before both events, may depend on the time-varying covariates, and the follow-up of a
#'   censored subject ends at the middle of the interval.
#' @param censoring_strata \code{NULL} (one censoring model for everybody) or a one-sided formula such as \code{~ g} that gives the censoring group of
#'   each subject from the covariates (a factor, character or numeric variable). \code{censoring} is then a named list with one entry per group
#'   level: a mechanism, a list of mechanisms or \code{NULL} (no censoring in that group). Groups draw their censoring times independently with
#'   their own streams; a \code{cens_administrative()} of a group censors the subjects of that group at that time, while \code{tau} stays the
#'   horizon of the truth. Needs \code{data} or \code{covariates}. Offered with \code{entry} too (the entry mechanism is not grouped).
#' @param entry \code{NULL} (every subject is followed from time 0) or the time of entry into observation (delayed entry, left truncation): one
#'   mechanism of \code{\link{sim_censoring}} (\code{cens_uniform()}, \code{cens_exponential()}, \code{cens_weibull()}, \code{cens_dependent()}; the entry
#'   may depend on the covariates, never on the event) or a function of \code{n} (or of \code{n} and the covariate \code{data}) that returns \code{n}
#'   non-negative times (evaluated in R). A subject is observed only if its observed time (event, censoring or \code{tau}) is later than its entry
#'   time; the others are discarded and redrawn until \code{n} are observed (needs \code{n} and \code{covariates}, not \code{data}). The data gain the
#'   column \code{entry}, before \code{time}; use \code{Event(time, status, entry = entry)}.
#' @param interval \code{NULL} (event times observed exactly or right-censored) or interval censoring by periodic examinations:
#'   \code{list(visits = , miss = 0, jitter = 0)}. \code{visits} holds the scheduled examination times (increasing, positive); each is missed
#'   with probability \code{miss} (in [0, 1)) and takes place at the scheduled time plus a normal error of standard deviation \code{jitter},
#'   drawn for every subject and examination. Follow-up ends at the censoring time or at \code{tau}; later examinations do not take place.
#'   One scheduled time gives current status data. The columns \code{time} and \code{status} are replaced by \code{left}, \code{right} and
#'   \code{status}: the event lies in \code{(left, right]}, \code{right = Inf} with \code{status = 0} when it was not detected. The outcome is
#'   \code{\link{Interval}(left, right)}, or \code{Interval(left, right, cause = status)} for several causes. Not offered with \code{entry},
#'   \code{round} or \code{target}.
#' @param cluster \code{NULL}, or \code{c(k, m)}: \code{k} clusters of \code{m} subjects each (then \code{n = k * m}; give \code{n} only if it agrees), or a
#'   one-sided formula such as \code{~ centre} that names a column of \code{data} or \code{covariates} (clusters of any sizes). The data gain the
#'   column \code{cluster} (integer, 1 to \code{k}) after \code{status}; for a formula the named column is used as it is. Without \code{frailty} the
#'   clusters carry no dependence. Not offered with \code{entry}.
#' @param frailty \code{NULL} or a list that describes an unobserved frailty \eqn{z} with mean one, which by default (\code{type = "conditional"})
#'   multiplies the hazard of every cause; with \code{scale = "subdistribution"} it multiplies the subdistribution hazard of the first cause (the model
#'   of \code{\link{fg}} with \code{frailty()}) and the hazard of the time distribution of the second. Elements:
#'   \code{dist} (\code{"gamma"}, default, or \code{"lognormal"}), \code{variance} (the variance of \eqn{z}, positive; required), \code{level}
#'   (\code{"cluster"}, the default when \code{cluster} is given: one frailty per cluster; or \code{"subject"}, the default without \code{cluster}),
#'   \code{shared_across_causes} (\code{TRUE}, default: one frailty for all causes of a subject or cluster; \code{FALSE}: one per cause) and \code{cor}
#'   (only with \code{shared_across_causes = FALSE}: a number or a \eqn{K \times K}{K x K} correlation matrix of the frailties of the causes, through a Gaussian
#'   copula; default independent). The causes need a proportional-hazards baseline (\code{scale = "PH"}). The stored truth is conditional on a frailty of one;
#'   the drawn frailties are in \code{x@truth$latent} (column \code{frailty}, or \code{frailty_<cause>}). Not offered with \code{entry} (the subjects discarded
#'   for an event before entry would change the distribution of the frailty among those that remain). Conditional frailties are not offered with the scales
#'   \code{"cif"} and \code{"cif_conditional"}. \code{type = "marginal"} (with the scales \code{"subdistribution"}, \code{"cif"} and
#'   \code{"cif_conditional"}; \code{dist = "gamma"}, one effect per cluster) keeps the cumulative incidence of the model as the marginal one and makes
#'   the event of the first cause dependent within a cluster: conditionally on \eqn{z},
#'   \eqn{P_1(t \mid x, z) = 1 - \exp[-z \psi^{-1}\{1 - P_1(t \mid x)\}]}{P_1(t | x, z) = 1 - exp[-z psi^-1(1 - P_1(t | x))]}, with \eqn{\psi}{psi} the
#'   Laplace transform of the gamma distribution (Scheike et al. 2010). The truth is then marginal, the one to compare with \code{cluster()} fits.
#' @param cure \code{NULL} or a list that makes a fraction of the subjects cured (they never fail): \code{type} (\code{"mixture"}, the default, or \code{"nonmixture"},
#'   the promotion-time model), \code{fraction} (required: the cured fraction when every covariate of \code{formula} is zero, one number in (0, 1)), and \code{formula}
#'   and \code{coef} (optional: a one-sided formula in the covariates and one log-odds coefficient per column, as in the \code{cure} formula of \code{\link{cure}}).
#'   The cured fraction of a subject is \eqn{\pi = \mathrm{expit}(\mathrm{logit}(\mathrm{fraction}) + \gamma^\top z)}{pi = expit(logit(fraction) + gamma'z)}. The
#'   single cause of \code{causes} is the latency of the subjects who are not cured (any baseline, PH or AFT, with covariates). Cured subjects have an infinite
#'   event time (\code{x@truth$latent$event}) and are observed as censored at \code{tau} or at their censoring time, so \code{tau} or \code{censoring} is required.
#'   The truth is the survival function of the population and the cured fraction (\code{x@truth$cure}). Needs exactly one cause; not offered with \code{frailty} or with
#'   the scales \code{"cif"}, \code{"cif_conditional"} and \code{"subdistribution"}.
#' @param target \code{NULL} or a list that states the wanted proportions instead of the parameters that produce them. \code{censored}: the censoring
#'   proportion of the population (one number in (0, 1)), including administrative censoring, \code{tau} and cured subjects; the one random mechanism of
#'   \code{censoring} (an exponential one when none is given) has its rate (for \code{cens_uniform()} its upper bound \code{max}) solved, its other
#'   parameters and its covariate effects kept. \code{events}: the shares of the causes among the observed events, one positive number per cause (named
#'   or in the order of \code{causes}; \code{c(2, 1)} means two events of the first cause for one of the second); the baseline hazard of the first cause
#'   is kept and those of the other causes are multiplied. Covariate coefficients are never changed. The values refer to the population: a sample of
#'   size \code{n} varies around them. The solved parameters are printed and stored in \code{x@settings$target}, and the truth is that of the solved model.
#' @param tau the administrative censoring time (one positive number; \code{Inf}, the default, for none). It is also the horizon of the
#'   restricted mean of the truth.
#' @param data a data frame of covariates (one row per subject), used by the \code{formula} of the causes and of the censoring model.
#' @param covariates instead of \code{data}: a named list that describes the covariates to draw, each element one of \code{\link{sim_normal}},
#'   \code{\link{sim_binary}}, \code{\link{sim_categorical}}, \code{\link{sim_uniform}}, \code{\link{sim_fixed}} or a function of \code{n} that
#'   returns \code{n} values (evaluated in R). Needs \code{n}; not together with \code{data}. The truth is then computed at one reference row
#'   (normal: the mean, binary: 0, categorical: the first level, uniform: the midpoint) unless \code{truth_at} is given; with a fixed or
#'   function covariate the default is the distinct rows of the generated data, as for \code{data}. The covariate columns are stored with the data.
#' @param cor correlation of the covariates drawn by the package: one number (the same for every pair) or a symmetric positive definite
#'   matrix with unit diagonal over them, in the order given (or named). It is the correlation of the underlying normal vector of a Gaussian
#'   copula, which equals the correlation of the covariates for normal ones only; the association of binary and categorical covariates is
#'   weaker. Default independent.
#' @param round \code{NULL} (times as drawn) or \code{list(step = s)}: the observed times become \code{ceiling(t / s) * s} (a time never becomes 0;
#'   a time past \code{tau} stays at \code{tau}), or \code{list(digits = d)}: rounded to \code{d} decimals, at least \code{10^-d}, to produce tied
#'   times. The latent times of the truth are not rounded.
#' @param separable \code{NULL} (default) or the request for the true separable effects of a treatment: \code{list(treatment = , cause = 1)},
#'   with \code{treatment} the name of a covariate that takes two values (a column of \code{data} or an element of \code{covariates}) and
#'   \code{cause} the number or name of the event of interest (with \code{scale = "discrete"} the first one). The treatment has two components:
#'   one acts as \eqn{a_Y}{a_Y} on the hazard of the event of interest, the other as \eqn{a_D}{a_D} on the hazards of all other causes. Needs at
#'   least two causes given by cause-specific hazards or \code{scale = "discrete"}, and \code{truth = TRUE}. Covariates whose \code{formula}
#'   uses the treatment are refused. The assignment of the treatment is randomised (\code{sim_binary(p)}) or depends on the covariates
#'   (\code{sim_binary(p, formula, coef)}, see \code{\link{sim_covariates}}).
#' @param time_covariates \code{NULL} (default) or covariates that change over follow-up, in discrete time (\code{scale = "discrete"}) or with
#'   hazards in continuous time (then \code{measure_times} is needed): a named list,
#'   one list per covariate, with \code{type} (\code{"binary"} or \code{"normal"}), \code{intercept} (one number: log odds for a binary
#'   covariate, mean for a normal one), \code{formula} (one-sided) and \code{coef} (one value per column), \code{sd} (normal only),
#'   \code{initial} (the model of the value at time 0: \code{intercept}, \code{formula}, \code{coef}, \code{sd}; default the same intercept and
#'   \code{sd} without covariates) and \code{component} (\code{"Y"} or \code{"D"}: which component of the treatment acts on the covariate,
#'   needed with \code{separable} when its formula uses the treatment). A formula may use the baseline covariates, the current value of a
#'   covariate listed earlier, the previous value of any covariate (written \code{name_lag}) and \code{k}, the number of the interval. The
#'   formulas of the causes and of the censoring use the values in force in the interval (and \code{name_lag}). Up to 98 covariates.
#' @param truth_paths number of covariate histories of the Monte Carlo truth with \code{time_covariates} (default 100000, divided among the
#'   covariate rows with at least 2000 each; from 1000 to 1e7). Not used otherwise.
#' @param measure_times \code{NULL} (default) or, for \code{time_covariates} with hazards in continuous time, the times at which the
#'   covariates are measured (increasing, starting at 0). A value holds from its measurement to the next one. The causes are cause-specific
#'   hazards of any baseline (one cause or several; no \code{tt}); their formulas use the current values, \code{name_lag} and \code{k}. The
#'   data have one row per subject and interval (\code{id}, \code{start}, \code{stop}, \code{status}); censoring mechanisms depend on the
#'   baseline covariates. Not offered with \code{separable}, \code{entry}, \code{interval}, \code{round}, \code{cure} or \code{target}.
#' @param weights \code{NULL} (default), a one-sided formula such as \code{~ w} or a function of the data frame of covariates: positive case
#'   weights, written to the column \code{weight}. They depend on the covariates only and do not change the model that generated the data.
#' @param trial \code{NULL} (default) or a trial layout made by \code{\link{sim_trial}}: staggered entry, analyses in calendar time
#'   or at numbers of events and changes of arm. Not with \code{entry}, \code{interval}, \code{round}, \code{target},
#'   \code{time_covariates}, \code{separable}, a finite \code{tau} or discrete time.
#' @param marker \code{NULL} (default) or a list that adds markers with a known relation to the event, for the study of
#'   \code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{calibration}}, \code{\link{cindex}}, \code{\link{decision_curve}} and
#'   \code{\link{assess}}: \code{time} (required), the horizon of the predicted risk, not later than \code{tau}; \code{cause} (default 1; number
#'   or name); \code{noise} (default 1), the standard deviation \eqn{\sigma}{sigma} of the error on the logit scale, 0 or at least 0.01;
#'   \code{intercept} (default 0) and \code{slope} (default 1, positive), the calibration intercept \eqn{\alpha}{alpha} and slope
#'   \eqn{\beta}{beta} of the predicted risk; \code{thresholds} (default 0, 0.01, ..., 0.5) of the net benefit; \code{rows} (default 5000, from
#'   100 to 20000), the number of covariate rows of the truth. Several markers: name them in \code{noise}, \code{intercept} or \code{slope},
#'   for example \code{noise = c(good = 0.5, poor = 2)}; their errors are independent. With \eqn{F} the true cumulative incidence of the
#'   cause at \code{time} given the covariates, the column \code{marker} (or the marker's name) is the score
#'   \eqn{M = \mathrm{logit}\,F + \sigma e}{M = logit F + sigma e}, \eqn{e} standard normal, and the column \code{marker_risk}
#'   (\code{<name>_risk}) is the predicted risk \eqn{\mathrm{expit}\{(M - \alpha)/\beta\}}{expit((M - alpha) / beta)}, so that
#'   \eqn{\mathrm{logit}\,F = \alpha + \beta\,\mathrm{logit}\,r}{logit F = alpha + beta logit r} when \eqn{\sigma = 0}{sigma = 0}. The markers
#'   do not change the event and censoring times. A true risk that is 0 or 1 to machine accuracy is taken as
#'   \eqn{10^{-12}}{1e-12} or \eqn{1 - 10^{-12}}{1 - 1e-12}. Needs covariates; not offered with \code{entry}, \code{time_covariates}, discrete time or
#'   a frailty that multiplies the hazard.
#' @param truth \code{TRUE} (default) computes the true cumulative incidence, survival and restricted mean; \code{FALSE} skips it.
#' @param times times at which the truth is evaluated (increasing). Default: 50 equally spaced times up to \code{tmax} (100 with a hazard function of time and covariates).
#' @param tmax largest time of the truth; default \code{tau} if finite, else the 0.99 quantile of the generated event times.
#' @param truth_at a data frame of covariate values at which the truth is computed (one row each, at least one); default: the distinct covariate rows of
#'   \code{data} (at most 50; more need this argument), or one row without covariates. Any number of rows may be named; the truth has one value per row,
#'   time and cause, so give few \code{times} with thousands of rows.
#' @param seed,rng random numbers as in \code{\link{power_surv}}: \code{rng = "R"} (default) uses R's generator (\code{seed = NULL}: the
#'   state of \code{set.seed()} governs the result; a number gives the same data on every call and leaves the session's generator
#'   as it was); \code{rng = "core"} uses the generator of the C++ core and needs a whole number as \code{seed}. The data of the first \eqn{m}
#'   subjects do not depend on \code{n} (also with \code{entry =}), unless a function given by the user draws covariates, censoring or entry
#'   times in a way that depends on the number asked for.
#' @return An S7 object of class \code{SurvXSim}. \code{as.data.frame()} gives the data: \code{entry} (only with \code{entry =}), \code{time}, \code{status} (0 censored, otherwise
#'   the cause code), \code{cluster} (only with \code{cluster =}) and the covariates of \code{data} or \code{covariates}. With \code{entry =}, \code{x@settings$discarded} is the number of subjects drawn and not observed before the
#'   last one observed, and \code{x@settings$generated} the number drawn up to that one. \code{summary()} adds the numbers of events by cause and the proportion censored; the
#'   truth is in \code{x@truth} (a list: \code{times}, \code{at} (the covariate rows), \code{cif} (array rows x times x causes), \code{survival}
#'   (rows x times), \code{rmst}, \code{tau_rmst}, and \code{latent}, the event and censoring times before censoring and, with \code{frailty}, the
#'   frailties drawn; with \code{frailty} also \code{x@truth$frailty}, the distribution, variance, level and sharing; \code{population}, when present,
#'   holds what \code{summary()} needs to compute the cumulative incidence of the whole population).
#' With \code{scale = "discrete"} the truth consists of step functions of the interval ends, \code{times} are the \code{breaks} unless given,
#' and \code{tau} is at most the last break. With \code{separable =}, \code{x@truth$separable} is a list: \code{treatment}, \code{levels}
#' (the values that stand for \eqn{a = 0} and \eqn{a = 1}), \code{cause}, \code{rows} (the number of covariate rows averaged over),
#' \code{identified}, \code{risk} (data frame \code{a_y}, \code{a_d}, \code{time}, \code{risk}: the cumulative incidence of the event of
#' interest under the four combinations) and \code{effects} (data frame \code{effect}, \code{contrast}, \code{time}, \code{difference},
#' \code{ratio}, in the layout of \code{\link{separable_effects}}).
#' With \code{marker =}, \code{x@truth$marker} is a list: \code{time}, \code{cause}, \code{rows} and \code{rows_drawn} (whether the covariate
#' rows were drawn from \code{covariates}), \code{summary} (one row for the true risk itself, \code{true_risk}, and one per marker:
#' \code{prevalence}, \code{auc}, \code{cindex}, \code{brier}, \code{brier_null}, \code{ipa}, \code{oe}, \code{ici}, \code{e50}, \code{e90},
#' \code{calibration_intercept}, \code{calibration_slope}), \code{calibration} (\code{marker}, \code{predicted}, \code{observed}),
#' \code{net_benefit} (\code{model}, \code{threshold}, \code{net_benefit}, with \code{"treat all"} and \code{"treat none"}) and
#' \code{true_risk}, the true risk of every subject.
#' @section Details:
#' True values of a marker. The covariate distribution is represented by \code{rows} covariate rows with equal probability: a new sample
#' drawn from \code{covariates}, or else the rows of the data (equally spaced ones of larger data). Over these rows the values are:
#' \code{auc}, the probability that a subject with an event of the cause by \eqn{t} has a larger score than a subject without it (all of the
#' latter, the controls of \code{\link{auc_t}}); \code{cindex}, the concordance truncated at \eqn{t} of Wolbers et al. (2014), the quantity
#' of \code{cindex(method = "uno", tau = t)}; \code{brier} and \code{ipa}, those of \code{\link{brier_score}}; \code{calibration}, the
#' probability of the event by \eqn{t} given the predicted risk; \code{oe}, \code{ici}, \code{e50}, \code{e90} of that curve;
#' \code{calibration_intercept} and \code{calibration_slope}, the logistic regression of the event indicator on the logit of the predicted
#' risk (with noise they differ from \code{intercept} and \code{slope}: noise lowers the slope); \code{net_benefit}, that of
#' \code{\link{decision_curve}}. Averages over the error of the marker are normal probabilities or the trapezoidal rule. The remaining error
#' is the Monte Carlo error of the covariate rows, which decreases with \code{rows}. The construction of the marker is an extension without
#' a published source.
#' The cause-specific hazards \eqn{h_k(t \mid x)}{h_k(t | x)} determine the whole process. For each subject the survival time \eqn{T} solves
#' \eqn{\sum_k H_k(T \mid x) = -\log U}{sum_k H_k(T | x) = -log U} (numerical inversion), and the cause is \eqn{k} with probability
#' \eqn{h_k(T) / \sum_j h_j(T)}{h_k(T) / sum_j h_j(T)} (Beyersmann et al. 2009, sec. 3.2). When every cause has a closed-form quantile (exponential, Weibull, Gompertz, log-normal, log-logistic) the same process is drawn faster as the minimum of independent latent times, one per cause, each by exact inversion of its own survival function; the cause is the index of the minimum (the two constructions give the same joint law of time and cause, ibid. sec. 3.1). The hazards are those of \code{\link{parsurv}}:
#' PH families \eqn{H(t) = \exp(\eta) H_0(t)}{H(t) = exp(eta) H0(t)} with \eqn{H_0 = t} (exponential), \eqn{t^\kappa}{t^kappa}
#' (Weibull) or \eqn{(e^{at} - 1)/a} (Gompertz); AFT families \eqn{\log T = \mu + \sigma W}{log T = mu + sigma W}; \code{rp} and \code{pwexp} as in
#' \code{\link{parsurv}}. A subject whose all-cause hazard stays bounded (for example a Gompertz hazard that falls) may never fail: its event
#' time is infinite and it is observed as censored at \code{tau} or at its censoring time; without either, the function stops with a message.
#'
#' With \code{tt} the hazard of cause \eqn{k} is \eqn{h_k(t \mid x) = h_{k0}(t \mid x) \exp\{\sum_j g_j(t) \gamma_j^\top z_j\}}{h_k(t | x) = h_k0(t | x) exp(sum_j g_j(t) gamma_j'z_j)}
#' (a hazard model with time-dependent coefficients, Therneau and Grambsch 2000, sec. 6.2). The time and the cause are drawn from the same two
#' steps as above (Beyersmann et al. 2009, sec. 3.2 and 4.5); the cumulative hazard and the true cumulative incidence are integrals computed by
#' the core with a 20-point Gauss-Legendre rule on panels in \eqn{\log t}{log t} that break at the cuts and at the knots of the baseline; the first panel starts low enough that the cumulative hazard below it is under
#' \eqn{10^{-7}}{1e-7}. With
#' \code{g = "log"} the hazard behaves near zero like a power of \eqn{t}; when this power is \eqn{-1} or less for some covariate value the
#' cumulative hazard is infinite and the specification is refused. A negative coefficient of a \code{"linear"} effect can bound the cumulative
#' hazard, so that some subjects never fail.
#'
#' With \code{tt} on the subdistribution scale the subdistribution hazard of the first cause is
#' \eqn{\lambda_1(t \mid x) = \lambda_{10}(t) \exp\{\beta^\top x + \sum_j g_j(t) \gamma_j^\top z_j\}}{lambda1(t | x) = lambda10(t) exp(beta'x + sum_j g_j(t) gamma_j'z_j)}
#' with \eqn{\lambda_{10} = p_0 G' / (1 - p_0 G)}{lambda10 = p0 G' / (1 - p0 G)} (Fine and Gray 1999), the form of the effects that
#' \code{\link{time_effects}} estimates for \code{\link{fg}}. A subject whose cumulative subdistribution hazard never reaches
#' \eqn{-\log U}{-log U} has the competing event, so that \eqn{F_2(t \mid x) = \{1 - F_1(\infty \mid x)\} G_2(t)}{F2(t | x) = (1 - F1(Inf | x)) G2(t)};
#' the integrals use the same quadrature. A positive coefficient of a \code{"linear"} effect can bring \eqn{F_1(\infty \mid x)}{F1(Inf | x)}
#' to one.
#'
#' With \code{tvc} the spline of a cause is \eqn{\log u(t) = s(\log t; \gamma + \delta^\top z)}{log u(t) = s(log t; gamma + delta'z)}, the
#' interaction of the covariate with the restricted cubic spline (Royston and Parmar 2002; Mozumder, Rutherford and Lambert 2018, eq. 21);
#' the coefficients are those of \code{\link{directcif}} with the same knots. The spline of every subject must increase with time, which is
#' checked exactly (the derivative is quadratic between knots); otherwise the specification is refused. Every incidence of a spline model
#' tends to one, so that with several causes the model is defined up to \code{tau} only (an extension of the mixture form below to a finite
#' horizon): cause \eqn{k} is drawn with probability \eqn{F_k(\tau \mid x)}{F_k(tau | x)}, which must add up to at most one, its time from
#' \eqn{F_k(t \mid x) / F_k(\tau \mid x)}{F_k(t | x) / F_k(tau | x)}, and the other subjects are censored at \code{tau}. The truth is then
#' available at times up to \code{tau} and \code{x@truth$plateau} is \code{NA}.
#'
#' With \code{scale = "subdistribution"} the cause of interest has \eqn{F_1(t \mid x) = 1 - \{1 - p_0 G(t)\}^{\exp(\beta'x)}}{F1(t | x) = 1 - (1 - p0 G(t))^exp(beta'x)}
#' (Fine and Gray 1999, sec. 6; Beyersmann et al. 2012, eq. 5.59), a proportional subdistribution hazard with baseline \eqn{p_0 G}{p0 G}. The subject has
#' cause 1 with probability \eqn{1 - (1 - p_0)^{\exp(\beta'x)}}{1 - (1 - p0)^exp(beta'x)}; given cause 1 its time is drawn from
#' \eqn{F_1(t \mid x) / F_1(\infty \mid x)}{F1(t | x) / F1(Inf | x)} by closed-form inversion, and otherwise it has the competing event at a time drawn
#' from the second cause (the book's eq. 5.61 with an exponential competing time). Using any proper baseline G and any competing distribution of the
#' package, instead of the unit exponential of Fine and Gray, is an extension. The cause-specific hazards of such data are not simple (Beyersmann et al.
#' 2012, sec. 5.3.6); the truth stored with the data is the exact cumulative incidence of both causes.
#'
#' With \code{scale = "cif"} the model is specified through the cumulative incidence \eqn{F_k(t \mid x)}{F_k(t | x)} of every cause (Jeong and Fine
#' 2006, 2007; generalized odds rate link \eqn{F = 1 - \{1 + \alpha e^{\eta} u(t)\}^{-1/\alpha}}{F = 1 - (1 + alpha exp(eta) u(t))^(-1/alpha)}). The subject has
#' cause \eqn{k} with probability \eqn{F_k(\infty \mid x)}{F_k(Inf | x)} and never fails with the rest of the probability; given cause \eqn{k} its
#' time has the distribution \eqn{F_k(t \mid x) / F_k(\infty \mid x)}{F_k(t | x) / F_k(Inf | x)} (the mixture form of Larson and Dinse 1985), drawn by
#' the closed-form inverse of the model for the Gompertz, Weibull and mixture baselines and by root finding for the others. Subjects who never
#' fail are observed as censored at the administrative time \code{tau} (or at their censoring time); without either the function stops. The
#' joint model does not force \eqn{\sum_k F_k(\infty \mid x) \le 1}{sum_k F_k(Inf | x) <= 1} (Shi, Cheng and Jeong 2013); a specification that breaks
#' it for a covariate row is refused with the row. In the constrained model the first cause is as above and the second takes the remaining mass
#' \eqn{1 - F_1(\infty \mid x)}{1 - F_1(Inf | x)} with the time distribution \code{cond}, so the sum is one for every covariate value. The truth
#' also holds the plateaus (\code{x@truth$plateau}).
#' With \code{entry =} the sampling is left truncation (Andersen et al. 1993, sec. III.3.1; Klein and Moeschberger 2003, sec. 3.4): a subject enters the
#' data only if it is still under observation at its entry time. The subjects are drawn in batches, the unobserved are discarded, and the first \eqn{n} observed are kept (the
#' number discarded is reported). The truth stored is that of the population (the cumulative incidence, survival and restricted mean given the covariates) and does not change with
#' the truncation, because the entry is independent of the event given the covariates; estimators that handle delayed entry (\code{Event(time, status, entry = entry)}) estimate it, those that
#' ignore the entry are biased upwards. \code{round} also rounds the entry times (positive ones), and the comparison is made on the rounded times.
#'
#' With \code{frailty =} the hazard of cause \eqn{k} of a subject is \eqn{z\, h_k(t \mid x)}{z h_k(t | x)}, with \eqn{z} gamma with shape and rate
#' \eqn{1/\theta}{1/theta} (mean 1, variance \eqn{\theta}{theta}; Clayton 1978; Hougaard 2000; Duchateau and Janssen 2008) or log-normal with
#' \eqn{\log z \sim N(-s^2/2, s^2)}{log z ~ N(-s^2/2, s^2)}, \eqn{s^2 = \log(1 + \theta)}{s^2 = log(1 + theta)} (Balan and Putter 2020). Subjects of a
#' cluster share the frailty of the cluster, which makes their times positively dependent; for the gamma frailty the marginal survival is
#' \eqn{(1 + \theta H(t))^{-1/\theta}}{(1 + theta H(t))^(-1/theta)} and Kendall's tau of two subjects of a cluster is \eqn{\theta/(\theta + 2)}{theta / (theta + 2)}.
#' The frailty enters as one extra covariate of the log hazard with coefficient one; the draw is the quantile function of the marginal
#' applied to one uniform number per unit (or to the normal score of a Gaussian copula when the frailties of the causes are correlated, which is an
#' extension of the sources, checked by simulation). With \code{censoring = cens_informative()} the censoring hazard is multiplied by the same frailty
#' raised to \code{strength}, so that censoring depends on the unobserved frailty of the event: it is offered only to study bias, the estimators of
#' the package assume independent censoring, and the printed output says so.
#'
#' With \code{cure =} and \eqn{\pi(z)} the cured fraction, \eqn{S_u(t \mid x)}{S_u(t | x)} the survival function of the latency of \code{causes}, the survival
#' function of the population is \eqn{S(t) = \pi + (1 - \pi) S_u(t)}{S(t) = pi + (1 - pi) S_u(t)} for \code{type = "mixture"} (Boag 1949; Berkson and Gage 1952;
#' Farewell 1982) and \eqn{S(t) = \pi^{1 - S_u(t)}}{S(t) = pi^(1 - S_u(t))} for \code{type = "nonmixture"} (Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999;
#' in this parametrisation, which is that of \code{\link{cure}} and of \pkg{flexsurvcure} (Lambert et al. 2007), \eqn{\pi} is the cured fraction). The mixture draw
#' is a Bernoulli draw of the cure followed by the latency; the promotion-time draw inverts \eqn{S} with one uniform number \eqn{u} (cured when
#' \eqn{u < \pi}{u < pi}, else \eqn{S_u(T) = 1 - \log u / \log \pi}{S_u(T) = 1 - log(u) / log(pi)}), which has the distribution of the minimum of a Poisson number of
#' latent times in the construction of Chen et al. (1999). The data can be fitted by \code{\link{cure}} with the same formulas.
#'
#' With \code{interval =} the event times are generated as described above and then observed only at examination times that are independent of
#' the event (Zeng, Mao and Lin 2016, sec. 2; for several causes, with the type of event known when it is detected, Mao, Lin and Zeng 2017,
#' sec. 2). \code{left} is the last attended examination before the event (0 when there is none) and \code{right} the first one at or after it.
#' An examination whose jittered time is zero or negative does not take place. The common schedule with missed examinations and normal
#' jitter is one choice of the sequence of examinations (an extension of the sources, which leave its distribution open). The latent exact
#' times are in \code{x@truth$latent$event}, and the stored truth is that of the event time, not changed by the examinations. A subject who
#' attends no examination has \code{left = 0} and \code{right = Inf}; it carries no information and the model functions drop it. Subjects who
#' never fail need no \code{tau} or \code{censoring} here, because follow-up ends with the last examination.
#'
#' With \code{target =} the proportions follow from independent censoring with survival function \eqn{G}: \eqn{P(\mathrm{censored}) = E\{1 - G(T)\}}{P(censored) = E(1 - G(T))}
#' and \eqn{P(\mathrm{cause}\ k\ \mathrm{observed}) = E\{1(\mathrm{cause} = k) G(T)\}}{P(cause k observed) = E(1(cause = k) G(T))} (Beyersmann et al. 2012, sec. 2.1.3).
#' The expectations are taken over a calibration sample of 200000 subjects drawn by the same generator (covariates, frailty and cure included), with
#' the censoring parameter solved by bisection; for \code{events} the hazards of causes 2, ..., K are updated by a fixed-point iteration with the same
#' random numbers until the log ratio of the shares differs from the target by less than 0.002 (an extension, checked against closed forms). The
#' error of the solved proportion from the calibration sample is about 0.001. Rounding of the times (\code{round}) is not taken into account.
#'
#' With \code{scale = "discrete"} the hazards of interval \eqn{j} are
#' \deqn{\mathrm{logit}\, h_Y(j \mid x) = \alpha_{Yj} + \beta_{Yj}^\top x_Y, \quad \mathrm{logit}\, h_D(j \mid x) = \alpha_{Dj} + \beta_{Dj}^\top x_D,}{logit h_Y(j | x) = alpha_Y(j) + beta_Y(j)'x_Y, logit h_D(j | x) = alpha_D(j) + beta_D(j)'x_D,}
#' the pooled logistic models of Stensrud et al. (2020), sec. 6.2, and within an interval the competing event precedes the event of interest
#' (Stensrud et al. 2021, Appendix E): \eqn{h_D}{h_D} is the probability of the competing event given no event before the interval and
#' \eqn{h_Y}{h_Y} that of the event of interest given also no competing event in the interval. An event of interval \eqn{j} has the time
#' \eqn{b_{j+1}}{b[j+1]}. The truth is
#' \eqn{F_Y(j) = \sum_{s \le j} h_Y(s) \{1 - h_D(s)\} S(s - 1)}{F_Y(j) = sum_(s <= j) h_Y(s) (1 - h_D(s)) S(s - 1)} with
#' \eqn{S(j) = \prod_{s \le j} \{1 - h_Y(s)\} \{1 - h_D(s)\}}{S(j) = prod_(s <= j) (1 - h_Y(s)) (1 - h_D(s))}. Censoring is drawn as in continuous
#' time (an event and a censoring at the same time count as the event).
#'
#' With \code{time_covariates =} the data follow Stensrud et al. (2021), sec. 2: in interval \eqn{j} come censoring, the competing event, the
#' event of interest and then the measurement of the covariates, which is in force in interval \eqn{j + 1}. The hazards are the logistic models
#' above with the values in force; a binary covariate has \eqn{\mathrm{expit}(\mathrm{intercept} + \gamma^\top z)}{expit(intercept + gamma'z)}
#' as its probability and a normal one is \eqn{\mathrm{intercept} + \gamma^\top z}{intercept + gamma'z} plus a normal error. The data have one row
#' per subject and interval (\code{id}, \code{start}, \code{stop}, \code{status}, covariates). The truth is the cumulative incidence averaged over
#' the covariate processes, computed by Monte Carlo: histories are drawn from the covariate models and the hazards are accumulated exactly
#' along each (no event is simulated); the largest standard error is stored in \code{x@truth$mcse}. With \code{separable =} this is the
#' g-formula (19) of the source: the hazard of the event of interest and the covariates of component \code{"Y"} use \eqn{a_Y}{a_Y}, the hazard
#' of the competing event and the covariates of component \code{"D"} use \eqn{a_D}{a_D}, with the same random numbers for the four
#' combinations. The covariates of component \code{"D"} are drawn before those of component \code{"Y"} and may not use their current values.
#' \code{x@truth$separable$estimators} names the weighted estimators of \code{\link{separable_effects}} that are consistent for the mechanism
#' (sec. 7.1): \code{"ipw_y"} when only covariates of component \code{"D"} depend on the treatment, \code{"ipw_d"} when only those of
#' component \code{"Y"} do, both when none does, and none when both do.
#'
#' With \code{separable =} the truth is the g-formula: the cumulative incidence of the event of interest with its hazard evaluated at
#' \eqn{a_Y}{a_Y} and the hazard of the competing event at \eqn{a_D}{a_D}, averaged over the covariates; in discrete time the sum above
#' (Stensrud et al. 2020, eq. 10), in continuous time
#' \deqn{P_1(t, a_Y, a_D) = E \int_0^t \exp\{-\Lambda_1(s | a_Y, W) - \Lambda_2(s | a_D, W)\} d\Lambda_1(s | a_Y, W)}{P_1(t, a_Y, a_D) = E int_0^t exp(-Lambda_1(s | a_Y, W) - Lambda_2(s | a_D, W)) dLambda_1(s | a_Y, W)}
#' (Martinussen and Stensrud 2020, sec. 2.4). The total effect is \eqn{(1,1) - (0,0)}, the direct effect \eqn{(1,0) - (0,0)} and the
#' indirect effect \eqn{(1,1) - (1,0)}, with the other decomposition in the same table. The expectation is the mean over the covariate rows of
#' the data, over 20000 equally spaced rows of larger data (2000 when a cause has \code{tt}, whose cumulative hazard needs its own quadrature
#' in every row). With a frailty the drawn values enter the average. A frailty shared by the causes, or correlated between the event of
#' interest and another cause, is an unobserved common cause of the events: the effects are those of the generating model but are not
#' identified from the covariates, \code{identified} is \code{FALSE} and the printed output says so.
#' @section Interpreting the result:
#' \code{status} follows the coding of \code{\link{Event}}: 0 is censored and 1, 2, ... are the causes. The truth is that of the generating model,
#' not of the sample: compare a fitted curve with \code{x@truth$cif}, a coefficient with \code{coef}, a restricted mean with
#' \code{x@truth$rmst}. The proportion of events and of censoring in \code{summary()} shows how informative a sample of this size is. \code{summary()}
#' also shows, with \code{target}, the target against the solved population value and the sample, and the true cumulative incidence at three times of
#' the truth grid for up to three covariate rows against the Aalen-Johansen estimate of the subjects with exactly those covariate values (\code{NA}
#' when fewer than 30 subjects have them, which is the rule for continuous covariates, or after their last follow-up time). In that case, and always with
#' \code{frailty}, a second table gives the cumulative incidence of the whole population (the true conditional values averaged over the covariates, and
#' over the frailties drawn) against the Aalen-Johansen estimate of all subjects. The average is taken over the covariate rows of the data, or over
#' 20000 equally spaced rows of larger data (with \code{entry}, over 20000 rows drawn without the truncation), so it differs from the value of the
#' covariate distribution by a Monte Carlo error that decreases with the number of rows. The estimate of all subjects ignores the covariates: it is
#' consistent when censoring and entry depend neither on the covariates nor on the frailty; a difference under \code{cens_dependent()},
#' \code{censoring_strata} or \code{cens_informative()} shows that bias and is not an error of the generator. With \code{frailty}, the truth of the first
#' table is for a frailty of one and is not to be compared with its estimate.
#' With \code{separable =}, \code{summary()} shows the four cumulative incidences and the total, direct and indirect effects at three times;
#' compare them with the estimates of \code{\link{separable_effects}}. That function works on a grid of intervals: on data generated with
#' \code{scale = "discrete"} and the same \code{breaks} it estimates exactly this quantity, while on data in continuous time a coarse grid
#' leaves a discretisation difference in the two crossed combinations that decreases as the intervals get shorter.
#' With \code{time_covariates}, analyse the data with \code{Event(stop, status, entry = start)}. The truth is marginal over the covariate
#' processes, so it is compared with an estimate that does not condition on them (the Aalen-Johansen estimate in \code{summary()}, which is
#' biased when censoring depends on a time-varying covariate), or with \code{separable_effects(id = "id")}. A model such as \code{\link{cox}}
#' with the covariate values in force estimates hazard ratios, which do not give the cumulative incidence by themselves.
#' @section Assumptions and how to check them:
#' Censoring and entry are independent of the event time given the covariates, except with \code{cens_informative()}, which breaks this on
#' purpose. With cause-specific hazards the causes are those of one competing-risks process, so no dependence between causes has to be specified
#' (Beyersmann et al. 2009, sec. 3.1); with the scales \code{"subdistribution"}, \code{"cif"} and \code{"cif_conditional"} the cumulative
#' incidence is specified directly. The generated times are checked against the exact distribution (Kolmogorov-Smirnov and cumulative-incidence
#' checks in \code{r/tests/testthat/test-simulate.R}); for one data set, compare an estimate with \code{x@truth} or read \code{summary()}.
#' The separable truth is a property of the generating model. To read it as a causal effect, the two components of the treatment must act
#' only on their own hazards, which the generating model satisfies by construction; estimating it from data further needs that no unmeasured
#' variable is a common cause of the two events (broken by a shared frailty).
#' The estimators of \code{\link{auc_t}} and \code{\link{brier_score}} weight by the censoring distribution without covariates, so their
#' agreement with the truth of a marker needs censoring that does not depend on the covariates.
#' @section Messages and common problems:
#' \code{'causes' must be ...}: the list of causes is empty or not a list of lists. \code{the ... baseline needs '...'}: a natural parameter of the
#' baseline is missing. \code{'coef' needs k values}: one coefficient per covariate column (factors give several columns). \code{a subject never
#' fails}: give \code{tau} or a \code{censoring} model. \code{'truth_at' is needed}: the data have more than 50 distinct covariate rows; name the rows wanted (\code{truth_at = data} for all of them).
#' \code{rng = "core" needs a whole number as seed}: give \code{seed}. \code{scale = "subdistribution" is given to the first of exactly two causes}:
#' the cause of interest comes first and has one competing cause. \code{'plateau' ... must be one number in (0, 1)}. \code{the specification of the
#' subdistribution was refused}: the baseline G must be a proper distribution without covariates (a Gompertz baseline with a negative shape is not).
#' \code{'entry' is not offered with 'data'}: use \code{covariates} so that discarded subjects can be redrawn. \code{'entry' ... sim_fixed()}: a fixed vector
#' cannot be redrawn; use a function of \code{n}. \code{'censoring' has no entry for the group(s)}: \code{censoring_strata} needs one named entry per group level. \code{fewer than 0.1\% of the subjects are observed}: the entry times are too late for the event and censoring times
#' (or for \code{tau}). \code{'entry' with a covariate given by a function: name the covariate rows}: give \code{truth_at} or \code{truth = FALSE}.
#' \code{give 'data' or 'covariates', not both}; \code{'covariates' needs 'n'}; \code{'cor' ... give 'covariates' too}. \code{covariate 'x': ... must give n values}: a fixed
#' vector or a user function returned the wrong length or missing values. \code{the covariate specification was refused}: a parameter is out of range
#' or \code{cor} is not a symmetric positive definite matrix with unit diagonal. \code{'round' ...}: \code{round} takes one of \code{step} (positive)
#' and \code{digits} (a whole number from 0 to 15). \code{'frailty$variance' must be one positive number}; \code{'frailty' at the level of the cluster needs 'cluster'};
#' \code{the frailty multiplies the hazard and needs a proportional-hazards baseline}: a log-normal, log-logistic or generalised gamma baseline is AFT by default,
#' give \code{scale = "PH"} where the family allows it or use another baseline. \code{'cluster' must be two positive whole numbers}; \code{'n' differs from the number
#' of subjects given by 'cluster'}. \code{cens_informative() needs 'frailty'} (and one frailty shared by the causes). \code{'entry' is not offered with 'cluster' or 'frailty'}. \code{'cure$fraction' must be one number in (0, 1)}; \code{'cure' needs exactly one cause}; \code{'cure' is not offered with 'frailty'}
#' (or with the scales of the cumulative incidence and subdistribution). \code{subjects never fail ... or they are cured}: give \code{tau} or a \code{censoring} model. \code{'target$censored' ... cannot be reached}: \code{tau}, administrative
#' censoring or the cured fraction already censor more than that (or the uniform lower bound allows less); the message states the attainable range.
#' \code{'target$events' ... needs a proportional-hazards specification}: the shares are solved only for cause-specific hazards with \code{scale = "PH"}.
#' \code{'target' solves one random censoring mechanism}; \code{'target' cannot be combined with a censoring function}; \code{'target' is not offered with 'entry'} or
#' \code{'censoring_strata'}. \code{'interval$visits' ... must be increasing positive numbers}; \code{'interval' is not offered with} \code{'entry'}
#' or \code{'round'}, and \code{'target'} not with \code{'interval'}; covariates may then not be named \code{left} or \code{right}.
#' \code{the specification is not a probability model ... add up to more than 1}: for the covariate row named, the plateaus of the causes of a joint
#' model of the cumulative incidence exceed one; lower \code{tau}, \code{p} or the coefficients, or use the constrained model.
#' \code{every cause of a joint model ... has the same 'formula'}: the covariates are common and the coefficients differ by cause.
#' \code{the link "GOR" needs its value}: give the number \eqn{\alpha}{alpha}. \code{'cond' ... must be one of}: the competing cause of the
#' constrained model needs one of the four time distributions.
#' \code{'tt': for some covariate values the cumulative hazard is infinite}: lower the coefficient of the \code{"log"} effect, raise the shape
#' of the baseline or bound the covariate. \code{'tt' ... needs a proportional-hazards baseline}; \code{'tt' is not offered with} \code{'cure'} or
#' with the scales of the cumulative incidence; \code{'tt' belongs to the first cause} (subdistribution scale). \code{'tvc' needs
#' baseline = "spline"}; \code{'tvc': 'coef' needs ...}: one value per covariate column and spline coefficient. \code{several causes with a
#' spline baseline ... give 'tau'}, or \code{'times' and 'tmax' must not exceed it}. \code{the spline log u(t) does not increase with time}:
#' change \code{theta} or the coefficients of \code{tvc}. \code{leave 'coef' out}: the coefficients are already part of \code{theta}. \code{unknown element(s)}: a misspelt element of a cause. \code{'tt': 'coef' needs ...}: one value per covariate column (for
#' \code{"step"}, per column and interval); \code{'cuts' must be increasing positive times}.
#' \code{'marker' ...}: \code{time} is missing, later than \code{tau} or than the last time of a baseline table; there are no covariates;
#' several markers are not named; a column name is already used; or the combination is refused (the message gives the reason).
#' \code{scale = "discrete" is given to exactly two causes}; \code{... is not offered with scale = "discrete"}: the message gives the reason.
#' \code{'breaks' ... must be increasing numbers that start at 0}; \code{'intercept' ... one finite number or one per interval};
#' \code{'times' must not exceed} the last break. \code{'separable' must be a list}; \code{... is not a covariate};
#' \code{... must take exactly two values}; \code{covariate(s) ... depend on the treatment}; \code{separable effects need ... at least two causes};
#' with the scales \code{"subdistribution"}, \code{"cif"} and \code{"cif_conditional"} the model is not given by the two hazards and the
#' request is refused; \code{'separable' asks for a truth} (not with \code{truth = FALSE}).
#' \code{the covariate name(s) ... are used for the outcome of the simulated data}: a covariate may not be named \code{time} or \code{status}.
#' \code{'truth_at': ... has the value(s) ..., which do not occur in the data}: give levels that the covariate has.
#' \code{'cor' must be a correlation above -1 and below 1}.
#' \code{'time_covariates' ... needs scale = "discrete"}; \code{'time_covariates' must be a named list}; \code{the name(s) ... are taken};
#' \code{'type' must be "binary" or "normal"}; \code{... is not drawn yet} (use \code{name_lag} or reorder);
#' \code{... depends on the treatment: say with component}; \code{the value at time 0 precedes the treatment};
#' \code{... draws the covariates of component "D" first}; \code{'target' ... is not offered} and \code{'censoring_strata' is not offered}
#' with discrete censoring; \code{'truth_paths' ... from 1000 to 1e7}.
#' @section Works with:
#' The data are an ordinary data frame (\code{as.data.frame()}), and the object itself can be given as \code{data}. The outcome is
#' \code{Event(time, status)}, with \code{entry = entry} for delayed entry. One cause: \code{\link{km}} (it stops on delayed entry; \code{\link{aj}} gives the entry-corrected estimate), \code{\link{cox}} (with
#' \code{frailty(cluster)} or \code{cluster(cluster)} for clusters), \code{\link{parsurv}}, \code{\link{cure}}. Several causes:
#' \code{\link{aj}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{directcif}}, \code{\link{pseudo_glm}} and \code{\link{cifreg_binom}}
#' (the last two stop on delayed entry). Data of one cause with \code{tt} can be fitted by \code{\link{cox}} with a \code{tt()} term and its
#' argument \code{tt}, and examined with \code{\link{ph_test}} and \code{\link{time_effects}}. Data with \code{tt} on the subdistribution scale can be fitted
#' by \code{\link{fg}} and examined with \code{\link{time_effects}} of that fit; data with \code{tvc} are fitted by
#' \code{directcif(baseline = "spline", tvc = )} with the same knots. Data with \code{interval} are fitted with \code{Interval()} by
#' \code{\link{turnbull}} (one cause), \code{\link{parsurv}} and \code{\link{directcif}} (joint estimator); the other model functions refuse
#' \code{Interval()} outcomes with a message, and \code{summary()} shows the truth without a sample estimate.
#' Data in discrete time are data in \code{time} and \code{status} and go to the same functions as other competing-risks data (their times are
#' tied by construction); \code{\link{separable_effects}} with \code{breaks} equal to those of the model estimates the separable truth.
#' Data with \code{time_covariates} are in counting-process form and go to the functions that accept delayed entry
#' (\code{Event(stop, status, entry = start)}: \code{\link{aj}}, \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}) and to
#' \code{\link{separable_effects}} with \code{id = "id"}. Functions that need one row per subject are not to be applied to these rows.
#' The model of Fine and Gray fitted by \code{\link{fg}} to covariates that depend on the subject's own history has no clear
#' interpretation, because such a covariate is not defined after a competing event; \code{fg()} runs on these rows, but its coefficients are
#' not estimates of a quantity of the generating model (use the cause-specific models).
#' The columns of \code{marker} go to \code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{calibration}} and
#' \code{\link{decision_curve}} (\code{<name>_risk}), to \code{\link{cindex}} (the score) and to \code{assess()} through
#' \code{\link{risk_input}}; the score can also be a covariate of a model. With \code{interval} these evaluators do not apply.
#' The integrated calibration index in \code{x@truth$marker} is that of the true calibration curve. The estimate of
#' \code{\link{calibration}} smooths with a working model (a spline of the complementary log-log of the predicted risk in a Cox model, with
#' competing risks in the model of Fine and Gray; Austin et al.) and need not converge to it when that model does not hold: with two
#' cause-specific hazards and 100000 subjects the estimate was 0.0995 and the true value 0.0864. \code{calibration(smoother = "pseudo")} uses
#' no such model.
#' \code{\link{sim_describe}} writes the complete data-generating mechanism of the object, and \code{\link{report}} puts it into an HTML file.
#' \code{\link{sim_censoring}}, \code{\link{sim_normal}} and the related constructors describe the
#' mechanisms. Not defined for a \code{SurvXSim} object: \code{plot()}, \code{coef()}, \code{vcov()}, \code{predict()} and the other generics
#' of a fitted model (the message says what to use).
#' @section Validation:
#' Generated times were compared with the exact distribution of every baseline (exponential, Weibull, Gompertz, log-normal, log-logistic,
#' generalised gamma, \code{rp}, \code{pwexp}; PH and AFT) by the Kolmogorov-Smirnov test, the cumulative incidence of the data with the truth for
#' competing causes, and the independent generators of \pkg{simsurv} and \pkg{flexsurv} (\code{rgengamma}); the subdistribution scale against the
#' same process written directly in R from the book's equations (Kolmogorov-Smirnov comparison in every covariate cell, proportions of the causes) and
#' by the recovery of the coefficients with \code{cmprsk::crr}; the models of the cumulative incidence by the uniformity of
#' \eqn{F_k(T)/F_k(\infty)}{F_k(T)/F_k(Inf)} for all eight baselines and three links, an independent closed form of the Gompertz model, the
#' empirical cumulative incidence of \code{cmprsk::cuminc} under censoring, and the recovery of the parameters by \code{\link{directcif}} (joint
#' and constrained). Clusters and frailty: moments and Kolmogorov-Smirnov distance of the frailty and of the marginal
#' event time against their closed forms, Kendall's tau within a cluster, the correlation of the frailties of two causes, the limit of the
#' Kaplan-Meier estimate under \code{cens_informative()}, and the recovery of the coefficient and of the frailty variance by \code{\link{cox}} and
#' \code{survival::coxph} with a gamma frailty (\code{validation/simulate/oracle_sim_frailty.R}). Cure models: the cured fraction by an exact binomial test and the
#' time of the uncured by Kolmogorov-Smirnov against the closed form of \eqn{S}, for six baselines and both types in every covariate cell, a two-sample
#' comparison with an independent generator written in plain R (including the Poisson latent-cause construction), and the recovery of the parameters by
#' \code{\link{cure}} and \code{flexsurvcure::flexsurvcure} (\code{validation/simulate/oracle_sim_cure.R}). Targets: the solved parameters against closed
#' forms (exponential and competing exponential causes, uniform censoring) and against an independent solution by numerical integration
#' (\code{validation/simulate/oracle_sim_target.R}). Covariates, censoring mechanisms, censoring groups and delayed entry: the exact
#' distributions, the observed proportions censored and entering against their closed forms, and truncation-corrected estimates against the
#' truth (the \code{oracle_sim_*} scripts of the same folder). Covariate-dependent censoring: \code{\link{directcif}} recovers the parameters of
#' the generating model with the joint estimator and with the weighted estimator when censoring is modelled
#' (\code{validation/simulate/oracle_sim_weighted.R}).
#' Interval censoring: every interval against the examination times recomputed independently in R, the probabilities of the observed intervals
#' against their closed forms for a fixed schedule, and the recovery of the parameters by \code{\link{parsurv}} and \code{\link{directcif}}
#' (\code{validation/simulate/oracle_sim_interval.R}).
#' Time-varying effects: the true survival function against its closed forms (a linear effect on an exponential baseline is a Gompertz model, a
#' logarithmic one on a Weibull baseline is a Weibull model, steps give a piecewise exponential), the cumulative incidences of two causes
#' against numerical integration, and the generated times against \code{simsurv::simsurv} (\code{validation/simulate/oracle_sim_tt.R}).
#' On the subdistribution scale the truth was compared with numerical integration and the times with the exact distribution and
#' \code{simsurv::simsurv}; for spline baselines with \code{tvc} the truth with \code{flexsurv::psurvspline}, the times with the same
#' distribution, and the parameters were recovered by \code{\link{directcif}} (\code{validation/simulate/oracle_sim_tvc.R}).
#' Discrete time and separable effects: the truth of discrete time against direct summation and that of continuous time against
#' \code{stats::integrate}, the data against an independent generator written in plain R, and \code{\link{separable_effects}} applied to
#' large simulated data; no package computes this truth (\code{validation/simulate/oracle_sim_separable.R}).
#' Time-varying covariates: the Monte Carlo truth against the exact g-formula of two binary covariates (difference 3e-4 with 100000
#' histories, 5e-5 with one million), the data against an independent generator and against subjects simulated under each intervention, and
#' \code{\link{separable_effects}} under each form of isolation (\code{validation/simulate/oracle_sim_timecov.R}).
#' @references
#' \itemize{
#'   \item Blanche et al. (2013); Wolbers et al. (2014), eqs. (2.3)-(2.4); Gerds et al. (2014), eq. (1); Austin et al. (2020);
#'     Vickers and Elkin (2006); Steyerberg et al. (2004) (true values of \code{marker}).
#'   \item Beyersmann et al. (2009), sec. 3 and appendix A. \code{sx_references("sim_surv")}.
#'   \item Fine and Gray (1999), sec. 6; Beyersmann, Allignol and Schumacher (2012), sec. 5.3.6 (subdistribution scale).
#'   \item Jeong and Fine (2006, 2007), Shi, Cheng and Jeong (2013), Larson and Dinse (1985) (scale \code{"cif"}).
#'   \item Therneau and Grambsch (2000), sec. 6.2 (time-varying effects, \code{tt}).
#'   \item Zeng, Mao and Lin (2016) and Mao, Lin and Zeng (2017), sec. 2 (interval censoring, \code{interval}).
#'   \item Mozumder, Rutherford and Lambert (2018), eq. 21 (time-varying effects of a spline baseline, \code{tvc}).
#'   \item Royston and Parmar (2002) and Friedman (1982) for the \code{rp} and \code{pwexp} families.
#'   \item Stensrud et al. (2020), eq. 10 and sec. 6.2; Stensrud et al. (2021), Appendix E; Martinussen and Stensrud (2020), sec. 2.4
#'     (discrete time and separable effects).
#' }
#' @seealso \code{\link{sim_describe}}, \code{\link{parsurv}}, \code{\link{csc}}, \code{\link{Event}}, \code{\link{power_surv}}
#' @examples
#' # 100 clusters of 5 subjects with a shared gamma frailty of variance 0.5 (fit with cox(... +
#' # frailty(cluster)))
#' sc <- sim_surv(causes = list(baseline = "weibull", rate = 0.2, shape = 1.2), cluster = c(100, 5),
#'                frailty = list(dist = "gamma", variance = 0.5), censoring = cens_exponential(0.05),
#'                  seed = 4)
#' head(as.data.frame(sc), 3)
#' # a mixture cure model: 30% cured when z = 0, a Weibull latency that depends on age; fit with cure()
#' cd <- sim_surv(n = 500, covariates = list(age = sim_normal(), z = sim_binary(0.5)),
#'                causes = list(baseline = "weibull", rate = 0.2, shape = 1.4, formula = ~ age,
#'                  coef = 0.5),
#'                cure = list(fraction = 0.3, formula = ~ z, coef = -0.8),
#'                  censoring = cens_administrative(20), seed = 2)
#' cd
#' # state the proportions instead of the rates: 30% censored, two events of 'death' for one of
#' # 'relapse'
#' tg <- sim_surv(n = 500, causes = list(death = list(baseline = "weibull", rate = 0.2, shape = 1.5),
#'                                       relapse = list(baseline = "exponential", rate = 0.1)),
#'                target = list(censored = 0.3, events = c(death = 2, relapse = 1)), seed = 3)
#' summary(tg)
#' # examinations every 6 months up to 5 years, 20% of them missed, times within about a week of the
#' # schedule
#' iv <- sim_surv(n = 300, causes = list(baseline = "weibull", rate = 0.2, shape = 1.3), seed = 6,
#'                interval = list(visits = seq(0.5, 5, 0.5), miss = 0.2, jitter = 0.02))
#' iv
#' turnbull(Interval(left, right) ~ 1, as.data.frame(iv), B = 0, test = FALSE)
#' # two markers of the five-year risk with true discrimination, calibration and net benefit
#' mk <- sim_surv(n = 500, covariates = list(x = sim_normal()), censoring = cens_exponential(0.05),
#'                causes = list(baseline = "weibull", rate = 0.15, shape = 1.3, formula = ~ x,
#'                  coef = 0.8),
#'                marker = list(time = 5, noise = c(good = 0.5, poor = 2), rows = 1000), seed = 9)
#' mk@truth$marker$summary[, c("marker", "auc", "brier", "calibration_slope")]
#' with(as.data.frame(mk), auc_t(time, status, good_risk, 5))
#' # observational treatment, two competing events in monthly intervals and the true separable effects
#' sp <- sim_surv(n = 1000, covariates = list(age = sim_normal(), trt = sim_binary(0.5,
#'   formula = ~ age, coef = 0.7)),
#'                causes = list(death = list(scale = "discrete", breaks = 0:12, intercept = -3,
#'                  formula = ~ trt + age, coef = c(-0.5, 0.4)),
#'                              other = list(scale = "discrete", intercept = -3.5, formula = ~ trt,
#'                                coef = 0.6)),
#'                separable = list(treatment = "trt"), seed = 7)
#' summary(sp)
#' # the same with blood pressure measured every month: treatment lowers it (component "D"), and it
#' # raises both hazards
#' tc <- sim_surv(n = 500, covariates = list(trt = sim_binary(0.5)),
#'                causes = list(death = list(scale = "discrete", breaks = 0:12, intercept = -3,
#'                  formula = ~ trt + bp, coef = c(-0.5, 0.3)),
#'                              other = list(scale = "discrete", intercept = -3.5,
#'                                formula = ~ trt + bp, coef = c(0.4, 0.5))),
#'                time_covariates = list(bp = list(type = "normal", intercept = 0,
#'                  formula = ~ bp_lag + trt, coef = c(0.7, -0.4), sd = 0.5,
#'                                                 component = "D", initial = list(intercept = 0,
#'                                                   sd = 1))),
#'                separable = list(treatment = "trt"), truth_paths = 5000, seed = 8)
#' tc
#' head(as.data.frame(tc))
#' # a treatment effect that fades with time (log hazard ratio -1 + 0.5 log t)
#' tv <- sim_surv(n = 500, covariates = list(trt = sim_binary(0.5)),
#'   censoring = cens_exponential(0.05), seed = 5,
#'                causes = list(baseline = "weibull", rate = 0.2, shape = 1.5, formula = ~ trt,
#'                  coef = -1,
#'                              tt = list(formula = ~ trt, g = "log", coef = 0.5)))
#' tv
#' set.seed(1)
#' d <- data.frame(x = rbinom(500, 1, 0.5))
#' # two causes with Weibull and exponential cause-specific hazards, exponential censoring
#' s <- sim_surv(data = d,
#'               causes = list(death = list(baseline = "weibull", rate = 0.2, shape = 1.5,
#'                 formula = ~ x, coef = 0.5),
#'                             relapse = list(baseline = "exponential", rate = 0.1)),
#'               censoring = list(baseline = "exponential", rate = 0.08), seed = 1)
#' s
#' head(as.data.frame(s))
#' # the true cumulative incidence of the first cause at the two covariate values
#' s@truth$cif[, 10, "death"]
#' # proportional subdistribution hazard (Fine and Gray design): beta = (1, -1), plateau 0.6, unit
#' # exponential baseline
#' d2 <- data.frame(z1 = rbinom(500, 1, 0.5), z2 = rbinom(500, 1, 0.5))
#' s2 <- sim_surv(data = d2, seed = 2,
#'                causes = list(a = list(scale = "subdistribution", plateau = 0.6,
#'                  baseline = "exponential", rate = 1,
#'                                       formula = ~ z1 + z2, coef = c(1, -1)),
#'                              b = list(baseline = "exponential", rate = 1, formula = ~ z1 + z2,
#'                                coef = c(1, 1))),
#'                censoring = list(baseline = "exponential", rate = 0.1))
#' s2
#' # joint model of the cumulative incidence (Gompertz baselines, PH link for cause 1 and PO link for
#' # cause 2)
#' s3 <- sim_surv(data = d2[, "z1", drop = FALSE], seed = 3, tau = 20,
#'                causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15,
#'                  link = "PH",
#'                                       formula = ~ z1, coef = 0.7),
#'                              b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.1,
#'                                link = "PO",
#'                                       formula = ~ z1, coef = -0.4)))
#' s3@truth$plateau
#' @export
sim_surv <- function(n = NULL, causes, data = NULL, covariates = NULL, cor = NULL, censoring = NULL, censoring_strata = NULL, entry = NULL, interval = NULL, cluster = NULL, frailty = NULL, cure = NULL, target = NULL, tau = Inf, round = NULL, separable = NULL, truth = TRUE, times = NULL,
                     tmax = NULL, truth_at = NULL, seed = NULL, rng = c("R", "core"), time_covariates = NULL, truth_paths = 100000, weights = NULL, measure_times = NULL, marker = NULL, trial = NULL) {
  .sx_check_args()
  cl <- match.call(); rng <- match.arg(rng)
  .sim_discrete_check(causes, entry, round, interval, cluster, frailty, cure)
  disc <- is.list(causes) && any(vapply(causes, function(cz) is.list(cz) && identical(cz$scale, "discrete"), NA))
  if (.sim_tv_censoring(censoring) && !disc)
    stop("censoring with scale = \"discrete\" changes between the intervals of discrete time and needs scale = \"discrete\" for both causes", call. = FALSE)
  if (!is.null(measure_times) && (disc || is.null(time_covariates)))
    stop("'measure_times' gives the measurement times of 'time_covariates' with hazards in continuous time (in discrete time they are the 'breaks' of the causes)", call. = FALSE)
  if (!is.null(time_covariates) && !disc) {
    if (is.null(measure_times)) stop("'time_covariates' with hazards in continuous time needs 'measure_times' (the times at which the covariates are measured, starting at 0)", call. = FALSE)
    if (!is.null(separable) || !is.null(entry) || !is.null(interval) || !is.null(round) || !is.null(cure))
      stop("'time_covariates' in continuous time is not offered with 'separable', 'entry', 'interval', 'round' or 'cure'", call. = FALSE)
  }
  if ((!is.null(time_covariates) || .sim_tv_censoring(censoring)) && !is.null(target))
    stop("'target' solves a censoring rate and hazard levels in continuous time and is not offered with 'time_covariates' or discrete censoring: set the intercepts", call. = FALSE)
  if (.sim_tv_censoring(censoring) && !is.null(censoring_strata)) stop("'censoring_strata' is not offered with censoring in discrete time: put the group into the 'formula' of 'censoring'", call. = FALSE)
  if (!is.numeric(truth_paths) || length(truth_paths) != 1L || !is.finite(truth_paths) || truth_paths < 1000 || truth_paths > 1e7 || truth_paths != base::round(truth_paths))
    stop("'truth_paths' (the number of covariate histories of the truth) must be a whole number from 1000 to 1e7", call. = FALSE)
  if (!is.null(truth_at) && (!is.data.frame(truth_at) || !nrow(truth_at)))
    stop("'truth_at' must be a data frame of covariate values with at least one row", call. = FALSE)
  if (.sim_hx_any(causes)) {
    if (!is.null(censoring_strata) || !is.null(entry) || !is.null(interval) || !is.null(cluster) || !is.null(frailty) || !is.null(cure) || !is.null(target) || !is.null(round) ||
        !is.null(separable) || !is.null(time_covariates) || !is.null(measure_times) || !is.null(weights) || !is.null(marker) || !is.null(trial))
      stop("a hazard function h(t, x) is offered with 'data' or 'covariates', 'censoring', 'tau' and the truth only; for the other options state the effects by 'formula', 'coef' and 'tt' with a baseline function of time", call. = FALSE)
    return(.sim_surv_hx(cl, n, causes, data, covariates, cor, censoring, tau, truth, times, tmax, truth_at, seed, rng))
  }
  linked <- is.list(causes) && any(vapply(c(list(causes), causes), function(cz) is.list(cz) && is.character(cz[["scale"]]) && cz[["scale"]][1L] %in% c("PO", "additive"), NA))
  if (linked && (!is.null(separable) || !is.null(time_covariates) || !is.null(target$events)))
    stop("scale = \"PO\" or \"additive\" is not offered with 'separable', 'time_covariates' or 'target$events' (they act on proportional cause-specific hazards)", call. = FALSE)
  iv <- if (!is.null(interval)) .sim_interval_parse(interval, entry, round, target, data, covariates)
  sep <- if (!is.null(separable)) .sim_sep_parse(separable, causes, data, covariates, truth)
  if (is.list(causes) && (!is.null(causes[["strata"]]) || !is.null(causes[["by"]]))) causes <- list(causes)
  bc <- .sim_base_convert(causes); causes <- bc$causes      # baselines from a table, a fitted model or a function become piecewise exponential
  ug <- .sim_user_g(causes)                                # last grid time and approximation error of functions g(t) in 'tt'
  bc$last <- min(bc$last, ug$last)
  stratified <- is.list(causes) && any(vapply(causes, function(cz) is.list(cz) && (!is.null(cz[["strata"]]) || !is.null(cz[["by"]])), NA))
  if (stratified && (!is.null(entry) || !is.null(target) || !is.null(separable) || !is.null(time_covariates) || disc))
    stop("a baseline by stratum ('strata' in a cause) is not offered with 'entry', 'target', 'separable', 'time_covariates' or discrete time", call. = FALSE)
  mk <- if (!is.null(marker)) .sim_marker_parse(marker, causes, entry, time_covariates, measure_times, frailty, tau, bc$last)
  ent <- NULL; trial_seed <- NULL
  if (!is.null(trial)) {
    if (!inherits(trial, "sx_simtrial")) stop("'trial' must be made by sim_trial()", call. = FALSE)
    if (!is.null(entry) || !is.null(interval) || !is.null(round) || !is.null(target) || !is.null(time_covariates) || !is.null(separable) || disc || is.finite(tau))
      stop("'trial' is not offered with 'entry', 'interval', 'round', 'target', 'time_covariates', 'separable', 'tau' or discrete time: the trial sets entry (accrual) and the end of follow-up (the analyses)", call. = FALSE)
    N <- if (!is.null(n)) n else if (is.data.frame(data)) nrow(data) else if (is.numeric(cluster)) cluster[1L] * cluster[2L]
    if (is.null(N) || length(N) != 1L || !is.finite(N) || N < 1) stop("give 'n' (one positive whole number) or 'data'", call. = FALSE)
    trial_seed <- .resolve_seed(seed, rng)
    seed <- as.integer(trial_seed)
    ent <- .sim_trial_entry(trial, as.integer(N), trial_seed)
    tau <- ent$end
  }
  switching <- !is.null(trial) && (trial$noncompliance > 0 || trial$dropin > 0)
  out <- (if (stratified) .sim_strata else .sim_surv_run)(cl, n, causes, data, covariates, cor, if (switching) NULL else censoring, if (switching) NULL else censoring_strata, entry, cluster, frailty, cure, target, tau, round, truth, times, tmax, truth_at, seed, rng, !is.null(iv), separable, time_covariates, as.integer(truth_paths), measure_times)
  if (!is.null(sep) && is.null(out@truth$separable))
    out@truth$separable <- if (is.null(time_covariates)) .sim_sep_truth(out, sep, causes) else .sim_sep_tv(out, sep, causes, censoring, time_covariates, data, as.integer(truth_paths))
  if (!is.null(mk)) out <- .sim_marker_apply(out, mk, causes, cure, covariates, cor, cluster, truth)
  if (!is.null(trial)) { out <- .sim_trial_apply(out, trial, ent, causes, cure, frailty, censoring, censoring_strata, trial_seed); tau <- Inf }
  if (!is.null(iv)) out <- .sim_interval_apply(out, iv)
  if (!is.null(weights)) out <- .sim_weights(out, weights)
  if (is.finite(bc$last)) {
    .sim_base_end(out, bc$last)
    out@settings$origin <- c(.sim_base_text(causes), ug$text)
  }
  # the evaluated arguments, from which sim_describe() writes the description (the unevaluated call is not enough)
  out@settings$spec <- list(n = n, causes = causes, data = if (!is.null(data)) list(columns = names(data), rows = nrow(data)), covariates = covariates, cor = cor,
    censoring = censoring, censoring_strata = censoring_strata, entry = entry, interval = interval, cluster = cluster, frailty = frailty, cure = cure, target = target, tau = tau,
    round = round, separable = separable, truth = truth, times = times, tmax = tmax, truth_at = truth_at, time_covariates = time_covariates, truth_paths = truth_paths, seed = seed, rng = rng, rng_kind = if (rng == "R") RNGkind(),
    versions = c(SurvX = unname(getNamespaceVersion("SurvX")), R = as.character(getRversion())))
  out@settings$spec[c("weights", "measure_times", "marker", "trial")] <- list(weights, measure_times, mk, trial)   # NULL entries are kept
  out
}

# case weights of the data: a function of the covariates only, so that they do not change the model that generated the data
.sim_weights <- function(out, weights) {
  d <- out@data
  if (!is.function(weights) && !(inherits(weights, "formula") && length(weights) == 2L))
    stop("'weights' must be a one-sided formula such as ~ w or a function of the data frame", call. = FALSE)
  if ("weight" %in% names(d)) stop("the data already have a column named \"weight\"", call. = FALSE)
  x <- d[, setdiff(names(d), c("time", "status", "left", "right")), drop = FALSE]
  w <- if (is.function(weights)) weights(x) else eval(weights[[2L]], x, environment(weights))
  if (!is.numeric(w) || !length(w) %in% c(1L, nrow(d)) || anyNA(w) || any(!is.finite(w)) || any(w <= 0))
    stop("'weights' must give one positive finite number per row", call. = FALSE)
  d$weight <- rep_len(as.double(w), nrow(d))
  out@data <- d
  out
}

# Baselines by stratum, as strata() of the models: a cause is given with 'strata' (a one-sided formula of one grouping variable) and 'by'
# (a named list, one element per level, of the parameters of that level, which replace those of the cause). Every level is generated for
# all subjects from the same random stream, and each subject keeps the draw of its own level; the numbers are therefore exactly those of a
# generator with parameters that differ between the subjects.
.sim_strata <- function(cl, n, causes, data, covariates, cor, censoring, censoring_strata, entry, cluster, frailty, cure, target, tau, round, truth, times, tmax, truth_at, seed, rng, ...) {
  has <- vapply(causes, function(cz) !is.null(cz[["strata"]]) || !is.null(cz[["by"]]), NA)
  forms <- lapply(causes[has], function(cz) cz[["strata"]]); by <- lapply(causes[has], function(cz) cz[["by"]])
  if (!all(vapply(forms, function(f) inherits(f, "formula") && length(f) == 2L, NA)) || length(unique(vapply(forms, function(f) paste(deparse(f), collapse = ""), ""))) != 1L)
    stop("every stratified cause needs the same one-sided formula 'strata', for example ~ centre", call. = FALSE)
  lev <- names(by[[1L]])
  if (!all(vapply(by, function(b) is.list(b) && !is.null(names(b)) && setequal(names(b), lev) && !anyDuplicated(names(b)) && all(vapply(b, is.list, NA)), NA)) || !length(lev))
    stop("'by' must be a named list with one list of parameters per level of 'strata' (the same levels in every stratified cause)", call. = FALSE)
  st <- forms[[1L]]
  group <- function(d) {
    g <- tryCatch(eval(st[[2L]], d, environment(st)), error = function(e) stop("'strata': ", conditionMessage(e), call. = FALSE))
    if (anyNA(g) || !all(as.character(g) %in% lev)) stop("'strata' has values without an element in 'by' (", paste(lev, collapse = ", "), ")", call. = FALSE)
    as.character(g)
  }
  if (is.null(seed)) { if (rng == "core") stop("rng = \"core\" needs 'seed'", call. = FALSE); seed <- sample.int(2147483646L, 1L) }
  run <- function(l, times, tmax) {
    cz <- lapply(causes, function(z) { if (is.null(z[["by"]])) return(z); p <- z[["by"]][[l]]; z$strata <- z$by <- NULL; z[names(p)] <- p; z })
    .sim_surv_run(cl, n, cz, data, covariates, cor, censoring, censoring_strata, entry, cluster, frailty, cure, target, tau, round, truth, times, tmax, truth_at, seed, rng, ...)
  }
  base <- run(lev[1L], times, tmax)
  if (truth && is.null(times)) times <- base@truth$times
  g <- group(base@data)
  d <- base@data; tr <- base@truth
  i <- which(g == lev[1L])
  ga <- if (truth) { if (!all(all.vars(st) %in% names(tr$at))) stop("'truth_at' must contain the variable of 'strata'", call. = FALSE); group(tr$at) }
  for (l in lev[-1L]) {
    r <- run(l, times, tmax)
    i <- which(g == l)
    d[i, c("time", "status")] <- r@data[i, c("time", "status")]
    tr$latent[i, ] <- r@truth$latent[i, ]
    if (truth) {
      a <- which(ga == l)
      tr$cif[a, , ] <- r@truth$cif[a, , , drop = FALSE]
      tr$survival[a, ] <- r@truth$survival[a, , drop = FALSE]
      tr$rmst[a] <- r@truth$rmst[a]
      if (!is.null(tr$plateau)) tr$plateau[a, ] <- r@truth$plateau[a, , drop = FALSE]
    }
  }
  tr$population <- NULL            # the population truth is not offered for baselines by stratum
  base@data <- d; base@truth <- tr
  base@settings$strata <- list(formula = st, levels = lev)
  base
}

# the columns of the outcome cannot be covariates too: the data would hold two columns of one name
.sim_check_names <- function(data) {
  bad <- intersect(names(data), c("time", "status"))
  if (length(bad)) stop("the covariate name(s) ", paste0("'", bad, "'", collapse = ", "), " are used for the outcome of the simulated data; rename them", call. = FALSE)
}
# the rows of 'truth_at' with the levels of the data, so that a formula gives the same columns for them (one row holds one level of a text column)
.sim_truth_levels <- function(at, data) {
  if (!is.data.frame(at) || is.null(data)) return(at)
  for (k in intersect(names(at), names(data))) {
    v <- data[[k]]
    if (!is.character(v) && !is.factor(v)) next
    lev <- if (is.factor(v)) levels(v) else sort(unique(v))
    miss <- setdiff(as.character(at[[k]]), lev)
    if (length(miss)) stop("'truth_at': '", k, "' has the value(s) ", paste(miss, collapse = ", "), ", which do not occur in the data (", paste(lev, collapse = ", "), ")", call. = FALSE)
    at[[k]] <- factor(as.character(at[[k]]), levels = lev, ordered = is.ordered(v))
  }
  at
}

.sim_surv_run <- function(cl, n, causes, data, covariates, cor, censoring, censoring_strata, entry, cluster, frailty, cure, target, tau, round, truth, times, tmax, truth_at, seed, rng, ic = FALSE, separable = NULL, time_covariates = NULL, truth_paths = 100000L, measure_times = NULL) {
  if (!is.null(target)) return(.sim_target(cl, target, n, causes, data, covariates, cor, censoring, censoring_strata, entry, cluster, frailty, cure, tau, round, truth, times, tmax, truth_at, seed, rng, separable))
  if (!is.null(entry) && (!is.null(cluster) || !is.null(frailty))) stop("'entry' (delayed entry) is not offered with 'cluster' or 'frailty': the subjects discarded because their event precedes their entry would change the frailty distribution of the subjects that remain, so that the stated variance and the truth would no longer describe the data", call. = FALSE)
  cid <- NULL; ncl <- NULL
  if (is.numeric(cluster)) {
    cc <- .sim_cluster_dims(cluster)
    if (!is.null(n) && !identical(as.numeric(n), as.numeric(cc[1L] * cc[2L]))) stop("'n' (", n, ") differs from the number of subjects given by 'cluster' (", cc[1L], " clusters of ", cc[2L], " = ", cc[1L] * cc[2L], "); give one of them", call. = FALSE)
    n <- cc[1L] * cc[2L]; cid <- rep(seq_len(cc[1L]), each = cc[2L]); ncl <- cc[1L]
  } else if (!is.null(cluster) && !inherits(cluster, "formula")) stop("'cluster' must be c(number of clusters, size of each cluster) or a one-sided formula naming a column of the covariates, such as ~ centre", call. = FALSE)
  if (!is.null(entry)) return(.sim_surv_entry(cl, entry, n, causes, data, covariates, cor, censoring, censoring_strata, tau, round, truth, times, tmax, truth_at, seed, rng, cure, separable))
  ref_at <- NULL
  if (!is.null(covariates)) {
    if (!is.null(data)) stop("give 'data' or 'covariates', not both", call. = FALSE)
    if (is.null(n) || !is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n > 1e8 || n != base::round(n)) stop("'covariates' needs 'n' (one positive whole number, at most 1e8)", call. = FALSE)
    seed <- .resolve_seed(seed, rng)
    data <- .sim_covariates(covariates, cor, as.integer(n), seed, rng)
    ref_at <- .sim_cov_ref(covariates)
    if (is.null(truth_at)) truth_at <- ref_at
  } else if (!is.null(cor)) stop("'cor' is the correlation of the drawn covariates: give 'covariates' too", call. = FALSE)
  if (!is.null(round)) .sim_round_times(1, round)
  if (!is.null(data)) {
    if (!is.data.frame(data)) stop("'data' must be a data frame of covariates", call. = FALSE)
    if (!is.null(n) && n != nrow(data)) stop("'n' (", n, ") and the number of rows of 'data' (", nrow(data), ") differ; give one of them", call. = FALSE)
    n <- nrow(data)
    .sim_check_names(data)
    if (truth) truth_at <- .sim_truth_levels(truth_at, data)
  }
  if (is.null(n) || !is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n > 1e8 || n != round(n)) stop("give 'n' (one positive whole number, at most 1e8) or 'data'", call. = FALSE)
  n <- as.integer(n)
  if (!is.list(causes) || !length(causes)) stop("'causes' must be a list of cause specifications (a list of lists for several causes)", call. = FALSE)
  if (!is.null(causes$baseline) || !is.null(causes$rate) || !is.null(causes$formula) || !is.null(causes$theta)) causes <- list(causes)      # one cause given directly
  if (!all(vapply(causes, is.list, NA))) stop("'causes' must be a list of lists: one list of baseline, scale, formula, coef and parameters per cause", call. = FALSE)
  K <- length(causes)
  if (K > 64L) stop("at most 64 causes", call. = FALSE)
  lab <- if (is.null(names(causes))) as.character(seq_len(K)) else ifelse(nzchar(names(causes)), names(causes), as.character(seq_len(K)))
  if (anyDuplicated(lab)) stop("the names of 'causes' must be distinct", call. = FALSE)
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0) stop("'tau' must be one positive number (Inf for none)", call. = FALSE)
  if (!is.logical(truth) || length(truth) != 1L || is.na(truth)) stop("'truth' must be TRUE or FALSE", call. = FALSE)
  if (inherits(cluster, "formula")) {
    if (is.null(data)) stop("'cluster' as a formula needs 'data' or 'covariates' that contain the cluster column", call. = FALSE)
    g <- tryCatch(eval(cluster[[2L]], data, environment(cluster)), error = function(e) stop("'cluster': ", conditionMessage(e), call. = FALSE))
    if (length(g) != n || anyNA(g)) stop("'cluster' must give one non-missing cluster per subject", call. = FALSE)
    cid <- as.integer(factor(g)); ncl <- max(cid)
  }
  if (!is.null(cid) && is.data.frame(data) && !inherits(cluster, "formula") && "cluster" %in% names(data)) stop("'data' already has a column named \"cluster\"; rename it or give 'cluster' as a formula", call. = FALSE)
  fr <- NULL; u1 <- NULL
  on_cif <- any(vapply(causes, function(cz) isTRUE(cz$scale %in% c("cif", "cif_conditional")), NA))
  on_sd <- any(vapply(causes, function(cz) isTRUE(cz$scale %in% "subdistribution"), NA))
  if (!is.null(frailty)) {
    seed <- .resolve_seed(seed, rng)
    fr <- .sim_frailty(frailty, cid, n, K, if (is.null(seed)) NULL else .seed_plus(seed, 2L))
    if (fr$type == "marginal") {
      if (!on_cif && !on_sd) stop("'frailty$type' = \"marginal\" is offered with scale = \"subdistribution\", \"cif\" or \"cif_conditional\"; on cause-specific hazards the frailty multiplies the hazards (type = \"conditional\")", call. = FALSE)
      s3 <- if (is.null(seed)) NULL else .seed_plus(seed, 3L)
      r <- .with_seed(s3, .C(SX_sim_cluster_uniform, as.integer(n), as.double(fr$variance), as.double(fr$lz[, 1L]), as.double(if (is.null(s3)) 0 else s3), as.integer(!.seed_core(s3)), out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
      .sx_rc(r$rc, "clustered draw")
      u1 <- r$out
    } else if (on_cif)
      stop("'frailty$type' = \"conditional\" multiplies a hazard and is not offered with scale = \"cif\" or \"cif_conditional\" (multiplied incidences of several causes need not add up to at most 1); use type = \"marginal\", which keeps the cumulative incidence of the model", call. = FALSE)
  }
  frc <- if (!is.null(fr) && fr$type == "conditional") fr      # the frailty that multiplies hazards (and conditions the stored truth)
  if (!is.null(fr) && fr$type == "marginal" && .sim_has_informative(censoring)) stop("cens_informative() needs a frailty of type \"conditional\" (it multiplies the censoring hazard by the frailty of the event)", call. = FALSE)
  if (is.null(fr) && .sim_has_informative(censoring)) stop("cens_informative() needs 'frailty': the censoring depends on the unobserved frailty shared with the event", call. = FALSE)
  if (!is.null(fr) && !fr$shared && .sim_has_informative(censoring)) stop("cens_informative() needs one frailty shared by the causes (shared_across_causes = TRUE)", call. = FALSE)
  has_tt <- any(vapply(causes, function(cz) !is.null(cz[["tt"]]), NA))
  if (has_tt && any(vapply(causes, function(cz) isTRUE(cz$scale %in% c("cif", "cif_conditional")), NA)))
    stop("'tt' is a time-varying effect on a hazard and is not offered with scale = \"cif\" or \"cif_conditional\"; use 'tvc' with a spline baseline (as directcif(tvc = ))", call. = FALSE)
  if (has_tt && !is.null(cure)) stop("'tt' is not offered with 'cure': the model of the package for the cured fraction (cure()) has no time-varying effect", call. = FALSE)
  cu <- NULL
  if (!is.null(cure)) {
    if (any(vapply(causes, function(cz) !is.null(cz[["offset"]]) || !is.null(cz[["anc"]]), NA)))
      stop("'cure' is not offered with 'offset' or 'anc': the model of the package for the cured fraction (cure()) accepts neither", call. = FALSE)
    if (!is.null(fr)) stop("'cure' is not offered with 'frailty': the model of the package for the cured fraction (cure()) has no frailty, and the stated truth would no longer describe the data", call. = FALSE)
    cu <- .sim_cure_parse(cure, causes, K, data, n)
  }
  dcens <- data
  if (!is.null(frc) && frc$shared) { dcens <- if (is.null(data)) data.frame(.sx_logz = fr$lz[, 1L]) else cbind(data, .sx_logz = fr$lz[, 1L]) }
  cx <- NULL; cens_kinds <- NULL
  censd <- NULL
  if (.sim_tv_censoring(censoring)) { censd <- censoring; censoring <- NULL }
  if (!is.null(censoring_strata)) {
    if (is.null(censoring)) stop("'censoring_strata' needs 'censoring': a named list with one entry (a mechanism, a list of mechanisms or NULL) per group", call. = FALSE)
    seed <- .resolve_seed(seed, rng)
    cr <- .sim_cens_groups(censoring, censoring_strata, dcens, n, seed, tau)
    tau <- cr$tau; cx <- cr$cx; cens_kinds <- cr$kinds; censoring <- NULL
  } else mech <- .sim_cens_parse(censoring)
  if (is.null(censoring_strata) && !is.null(mech)) {
    seed <- .resolve_seed(seed, rng)
    cr <- .sim_cens_times(mech, dcens, n, seed, tau)
    tau <- cr$tau; cx <- cr$cx; cens_kinds <- cr$kinds; censoring <- NULL
  }
  if (!is.null(measure_times)) {
    if (!is.null(censoring)) {
      seed <- .resolve_seed(seed, rng)
      cr <- .sim_cens_times(list(.sim_cens("model", spec = censoring)), dcens, n, seed, tau)
      cx <- cr$cx
    }
    res <- .sim_surv_tvc(cl, n, causes, lab, data, time_covariates, measure_times, tau, truth, times, tmax, truth_at, truth_paths, seed, rng, cx, cens_kinds, fr, cid)
    res@settings$covariates <- names(covariates)
    return(res)
  }
  if (any(vapply(causes, function(cz) isTRUE(cz$scale %in% c("cif", "cif_conditional")), NA))) {
    res <- .sim_surv_cif(cl, n, causes, lab, data, censoring, tau, truth, times, tmax, truth_at, seed, rng, cx, cens_kinds, u1)
    if (!is.null(round)) res@data$time <- .sim_tie_times(res@data$time, round, tau)
    if (!is.null(cid) && !inherits(cluster, "formula")) res@data <- data.frame(res@data[1:2], cluster = cid, res@data[-(1:2)], check.names = FALSE)
    if (!is.null(cid)) res@settings$clusters <- c(n = ncl, size_min = min(tabulate(cid)), size_max = max(tabulate(cid)))
    if (!is.null(fr)) {
      res@settings$frailty <- fr[c("dist", "variance", "level", "shared", "cor", "type")]
      res@truth$frailty <- res@settings$frailty
      res@truth$latent$frailty <- .sx_ew("exp", fr$lz[, 1L])
    }
    res@settings$covariates <- names(covariates); res@settings$ties <- !is.null(round)
    return(res)
  }
  sub_flag <- vapply(causes, function(cz) identical(cz$scale, "subdistribution"), NA)
  sub <- any(sub_flag)
  has_cens <- !is.null(censoring)
  disc <- any(vapply(causes, function(cz) identical(cz$scale, "discrete"), NA))
  if ((has_tt || !is.null(cu) || disc) && has_cens) {      # the generators of time-varying effects, of cure and of discrete time take censoring times: draw them from the stated model
    seed <- .resolve_seed(seed, rng)
    cr <- .sim_cens_times(list(.sim_cens("model", spec = censoring)), dcens, n, seed, tau)
    cx <- cr$cx; censoring <- NULL; has_cens <- FALSE
  }
  if (disc && (!is.null(time_covariates) || !is.null(censd))) {
    if (is.null(times) && !is.null(tmax)) times <- causes[[1L]][["breaks"]][.sx_cmp("le", causes[[1L]][["breaks"]], tmax)]
    tv <- .sim_tv_parse(time_covariates, names(data))
    if (length(tv) && length(bad <- intersect(names(data), c("id", "start", "stop", "status", "k"))))
      stop("with 'time_covariates' the data have the columns id, start, stop and status: rename the covariate(s) ", paste(bad, collapse = ", "), call. = FALSE)
    res <- .sim_surv_tv(cl, n, causes, lab, data, tv, censd, tau, truth, times, truth_at, truth_paths, seed, rng, cx, cens_kinds)
    res@settings$covariates <- names(covariates)
    return(res)
  }
  if (disc) {
    res <- .sim_surv_discrete(cl, n, causes, lab, data, tau, truth, times, tmax, truth_at, seed, rng, cx, cens_kinds, has_cens)
    res@settings$covariates <- names(covariates)
    return(res)
  }
  sdinfo <- NULL
  if (sub) {
    if (!identical(unname(which(sub_flag)), 1L) || K != 2L) stop("scale = \"subdistribution\" is given to the first of exactly two causes (the cause of interest); the second is the competing cause, a cause-specific specification (",
      "more competing causes are not offered with the subdistribution scale)", call. = FALSE)
    s1 <- causes[[1L]]
    p0 <- s1$plateau
    if (!is.numeric(p0) || length(p0) != 1L || is.na(p0) || p0 <= 0 || p0 >= 1) stop("cause '", lab[1L], "': 'plateau' (the limit of the baseline subdistribution, F_10(Inf)) must be one number in (0, 1)", call. = FALSE)
    es <- .sim_spec(list(baseline = "exponential", rate = 1, formula = s1$formula, coef = s1$coef, offset = s1$offset), data, n, paste0("cause '", lab[1L], "'"))
    if (!is.null(s1[["anc"]])) stop("cause '", lab[1L], "': 'anc' is not offered for the baseline G of a subdistribution, which carries no covariates", call. = FALSE)
    if (!is.null(causes[[2L]][["tt"]])) stop("cause '", lab[2L], "': with scale = \"subdistribution\" the time-varying effect 'tt' belongs to the first cause (its subdistribution hazard); the second cause is a time distribution", call. = FALSE)
    gs <- s1[setdiff(names(s1), c("scale", "plateau", "formula", "coef", "tt", "offset"))]
    if (!length(gs)) stop("cause '", lab[1L], "': give the baseline G of the subdistribution (a proper distribution, for example baseline = \"weibull\", rate = 1, shape = 1), without covariates", call. = FALSE)
    specs <- list(.sim_spec(gs, data, n, paste0("cause '", lab[1L], "' (baseline of the subdistribution)")), .sim_spec(causes[[2L]], data, n, paste0("cause '", lab[2L], "'"), anc_ok = TRUE))
    if (identical(causes[[2L]]$scale, "subdistribution")) stop("only the first cause can have scale = \"subdistribution\"", call. = FALSE)
    if (has_cens) specs[[3L]] <- .sim_spec(censoring, data, n, "the censoring model")
    pb <- es$p; beta <- if (pb) es$theta[-1L] else 0
    if (!is.null(frc)) {
      es$X <- cbind(es$X, frc$lz[, 1L]); beta <- c(if (pb) beta, 1); pb <- pb + 1L
      specs[[2L]] <- .sim_spec_frailty(specs[[2L]], frc$lz[, if (frc$shared) 1L else 2L], paste0("cause '", lab[2L], "'"))
    }
    pk <- .sim_pack(specs, 0L); pk$xoff <- pk$xoff + pb
    X <- cbind(es$X, do.call(cbind, lapply(specs, .sim_X))); ldx <- ncol(X)
    if (has_tt) specs[[1L]]$tt <- .sim_tt_parse(s1[["tt"]], data, n, paste0("cause '", lab[1L], "'"))
    sdinfo <- list(p0 = p0, pb = pb, beta = beta, es = es)
  } else {
    specs <- lapply(seq_len(K), function(k) .sim_spec(causes[[k]], data, n, paste0("cause '", lab[k], "'"), tt_ok = TRUE, anc_ok = TRUE, link_ok = is.null(cu)))
    if (!is.null(frc)) for (k in seq_len(K)) specs[[k]] <- .sim_spec_frailty(specs[[k]], frc$lz[, if (frc$shared) 1L else k], paste0("cause '", lab[k], "'"))
    if (has_cens) specs[[K + 1L]] <- .sim_spec(censoring, data, n, "the censoring model")
    pk <- .sim_pack(specs, 0L)
    X <- do.call(cbind, lapply(specs, .sim_X)); ldx <- ncol(X)
  }
  if (is.null(X) || ldx == 0L) { X <- matrix(0, n, 0L); ldx <- 0L }
  if (ldx > 0L && !is.matrix(X)) X <- as.matrix(X)
  seed <- .resolve_seed(seed, rng)
  kn <- as.double(if (length(pk$knots)) pk$knots else 0)
  linked <- vapply(specs[seq_len(K)], function(s) if (is.null(s$link)) 0L else s$link, 0L)
  if (has_tt && any(linked > 0L)) stop("'tt' of one cause is not offered together with scale = \"PO\" or \"additive\" of another", call. = FALSE)
  additive <- !sub && any(linked == 2L)
  if (additive) .sim_additive_check(pk, K, X, lab, "of the data")
  tv <- if (has_tt) .sim_tt_pack(lapply(specs[seq_len(K)], function(s) s$tt), n) else NULL
  tt_msg <- paste0("'tt': for some covariate values the cumulative hazard is infinite at every positive time: with g = \"log\" the hazard behaves like t to the power ",
                   "(shape - 1 + coef'z) near zero, and this power must exceed -1")
  o <- .with_seed(seed, if (has_tt && sub) .C(SX_sim_sd_tt, as.integer(n), as.integer(ldx), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots,
        kn, as.double(pk$theta), as.double(if (ldx) t(X) else 0), as.integer(tv$nt), as.integer(tv$type), as.double(tv$cut), as.double(tv$coef), as.double(t(tv$W)), as.double(tau), as.double(if (is.null(seed)) 0 else seed),
        as.integer(!.seed_core(seed)), as.integer(!is.null(u1)), as.double(if (is.null(u1)) 0 else u1), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      else if (has_tt) .C(SX_sim_tt, as.integer(n), as.integer(K), as.integer(ldx), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, kn, as.double(pk$theta), as.double(if (ldx) t(X) else 0),
        as.integer(tv$nt), as.integer(tv$cause), as.integer(tv$type), as.double(tv$cut), as.double(tv$coef), as.double(t(tv$W)), as.double(tau), as.double(if (is.null(seed)) 0 else seed),
        as.integer(!.seed_core(seed)), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      else if (!is.null(cu)) .C(SX_sim_cure, as.integer(n), as.integer(cu$mixture), as.integer(ldx), as.integer(cu$pz), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, kn, as.double(pk$theta),
        as.double(if (ldx) t(X) else 0), as.double(if (cu$pz) t(cu$Z) else 0), as.double(cu$g0), as.double(if (cu$pz) cu$gamma else 0), as.double(tau), as.double(if (is.null(seed)) 0 else seed),
        as.integer(!.seed_core(seed)), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      else if (sub) .C(SX_sim_sd, as.integer(n), as.integer(has_cens), as.integer(ldx), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots,
        kn, as.double(pk$theta), as.double(if (ldx) t(X) else 0), as.double(tau), as.double(if (is.null(seed)) 0 else seed),
        as.integer(!.seed_core(seed)), as.integer(!is.null(u1)), as.double(if (is.null(u1)) 0 else u1), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX") else .C(SX_sim_cs, as.integer(n), as.integer(K), as.integer(has_cens), as.integer(ldx), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots,
        as.double(if (length(pk$knots)) pk$knots else 0), as.double(pk$theta), as.double(if (ldx) t(X) else 0), as.double(tau), as.double(if (is.null(seed)) 0 else seed),
        as.integer(!.seed_core(seed)), time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  if (sub && identical(as.integer(o$rc), -2L)) stop("the specification of the subdistribution was refused: the baseline G of cause '", lab[1L], "' must be a proper distribution without covariates (its cumulative hazard has to grow without bound: ",
    "a Gompertz baseline with a negative shape is not allowed), 'plateau' must be in (0, 1) and the covariate values and parameters must be finite", call. = FALSE)
  if (has_tt && identical(as.integer(o$rc), -3L)) stop(tt_msg, call. = FALSE)
  .sx_rc(o$rc, "simulation of survival data")
  o <- .sim_apply_cx(o, cx)
  if (!ic && any(is.infinite(o$time))) stop(sum(is.infinite(o$time)), " subject(s) never fail (the all-cause hazard stays bounded, or they are cured) and are not censored: give 'tau' or a 'censoring' model", call. = FALSE)
  d <- data.frame(time = if (is.null(round)) o$time else .sim_tie_times(o$time, round, tau), status = o$cause)
  if (!is.null(cid) && !inherits(cluster, "formula")) d$cluster <- cid
  if (!is.null(data)) d <- cbind(d, data)
  tr <- NULL
  if (truth) {
    tm <- if (!is.null(tmax)) tmax else if (is.finite(tau)) tau else stats::quantile(o$tlat[is.finite(o$tlat)], 0.99, names = FALSE)
    if (!is.numeric(tm) || length(tm) != 1L || !is.finite(tm) || tm <= 0) stop("'tmax' must be one positive number", call. = FALSE)
    if (is.null(times)) times <- .sx_seq(0, tm, 50L)
    if (!is.numeric(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0) || is.unsorted(times)) stop("'times' must be increasing non-negative numbers", call. = FALSE)
    tm <- max(tm, max(times))
    # covariate rows of the truth: the columns each specification reads, taken from truth_at or the distinct rows of data
    at <- truth_at
    if (is.null(at)) at <- if (is.null(data)) data.frame(row = 1L)[, 0L] else unique(data)
    if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
    nx <- if (ncol(at) == 0L) 1L else nrow(at)
    if (nx > 50L && is.null(truth_at)) stop("'truth_at' is needed: the data have ", nx, " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
    fms <- lapply(causes, function(cz) cz$formula)
    nmat <- (if (sub) c(sdinfo$pb, specs[[2L]]$p) else vapply(specs[seq_len(K)], function(sp) sp$p, 0L)) - if (is.null(frc)) 0L else 1L
    atx <- if (ncol(at)) at else data.frame(.r = rep(1L, nx))
    mats <- lapply(seq_len(K), function(k) {
      fm <- fms[[k]]
      m <- if (is.null(fm)) matrix(0, nx, 0L) else { m <- stats::model.matrix(fm, atx); m[, colnames(m) != "(Intercept)", drop = FALSE] }
      cbind(m, .sim_offset(causes[[k]][["offset"]], atx, nx, paste0("cause '", lab[k], "' (in 'truth_at')")))
    })
    for (k in seq_len(K)) if (ncol(mats[[k]]) != nmat[k]) stop("'truth_at' does not give the covariate columns of cause '", lab[k], "' (a factor level may be missing)", call. = FALSE)
    if (!is.null(frc)) mats <- lapply(mats, function(m) cbind(m, matrix(0, nx, 1L)))       # the truth is conditional on a frailty of one (log frailty 0)
    mats <- lapply(seq_len(K), function(k) {
      s <- if (sub && k == 1L) NULL else specs[[k]]
      if (is.null(s$A)) return(mats[[k]])
      cbind(mats[[k]], .sim_anc(causes[[k]][["anc"]], atx, nx, if (is.null(causes[[k]]$baseline)) "weibull" else causes[[k]]$baseline,
                                if (s$aft) "AFT" else "PH", s$knots, paste0("cause '", lab[k], "' (in 'truth_at')")))
    })
    Xt <- if (any(vapply(mats, ncol, 0L) > 0L)) do.call(cbind, mats) else matrix(0, nx, 0L)
    ldt <- ncol(Xt)
    tau_r <- if (is.finite(tau)) tau else tm
    if (isTRUE(attr(at, "sx_all"))) tau_r <- 0      # internal call for the true risks of many rows: no restricted mean
    m <- length(times)
    if (!is.null(cu)) {
      Zt <- .sim_cure_z(cu, at, nx, data)
      pkt <- .sim_pack(specs[1L], ldt)
      r <- .C(SX_sim_cure_truth, as.integer(nx), as.integer(cu$mixture), as.integer(ldt), as.integer(cu$pz), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, as.double(if (length(pkt$knots)) pkt$knots else 0),
              as.double(pkt$theta), as.double(if (ldt) t(Xt) else 0), as.double(if (cu$pz) t(Zt) else 0), as.double(cu$g0), as.double(if (cu$pz) cu$gamma else 0), as.integer(m), as.double(times), as.double(tau_r),
              pi = double(nx), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      r$cif <- .sx_ew("complement", r$surv)
    } else if (sub && has_tt) {
      pkt <- .sim_pack(specs[1:2], 0L); pkt$xoff <- pkt$xoff + sdinfo$pb
      tvt <- .sim_tt_pack(list(.sim_tt_parse(causes[[1L]][["tt"]], if (ncol(at)) at else data.frame(.r = rep(1L, nx)), nx, paste0("cause '", lab[1L], "'")), NULL), nx)
      if (!identical(tvt$label, tv$label)) stop("'truth_at' does not give the covariate columns of 'tt' (a factor level may be missing)", call. = FALSE)
      r <- .C(SX_sim_sd_tt_truth, as.integer(nx), as.integer(ldt), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots,
              as.double(if (length(pkt$knots)) pkt$knots else 0), as.double(pkt$theta), as.double(if (ldt) t(Xt) else 0), as.integer(tvt$nt), as.integer(tvt$type), as.double(tvt$cut), as.double(tvt$coef), as.double(t(tvt$W)),
              as.integer(m), as.double(times), as.double(tau_r), cif = double(nx * m * K), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      if (identical(as.integer(r$rc), -3L)) stop(tt_msg, call. = FALSE)
    } else if (sub) {
      pkt <- .sim_pack(specs[1:2], 0L); pkt$xoff <- pkt$xoff + sdinfo$pb
      r <- .C(SX_sim_sd_truth, as.integer(nx), as.integer(ldt), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots,
              as.double(if (length(pkt$knots)) pkt$knots else 0), as.double(pkt$theta), as.double(if (ldt) t(Xt) else 0), as.integer(m), as.double(times), as.double(tau_r),
              cif = double(nx * m * K), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    } else if (has_tt) {
      pkt <- .sim_pack(specs[seq_len(K)], ldt)
      atd <- if (ncol(at)) at else data.frame(.r = rep(1L, nx))
      tvt <- .sim_tt_pack(lapply(seq_len(K), function(k) if (is.null(causes[[k]][["tt"]])) NULL else .sim_tt_parse(causes[[k]][["tt"]], atd, nx, paste0("cause '", lab[k], "'"))), nx)
      if (!identical(tvt$label, tv$label)) stop("'truth_at' does not give the covariate columns of 'tt' (a factor level may be missing)", call. = FALSE)
      r <- .C(SX_sim_tt_truth, as.integer(nx), as.integer(K), as.integer(ldt), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, as.double(if (length(pkt$knots)) pkt$knots else 0),
              as.double(pkt$theta), as.double(if (ldt) t(Xt) else 0), as.integer(tvt$nt), as.integer(tvt$cause), as.integer(tvt$type), as.double(tvt$cut), as.double(tvt$coef), as.double(t(tvt$W)),
              as.integer(m), as.double(times), as.double(tau_r), cif = double(nx * m * K), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
      if (identical(as.integer(r$rc), -3L)) stop(tt_msg, call. = FALSE)
    } else {
      pkt <- .sim_pack(specs[seq_len(K)], ldt)
      if (additive) .sim_additive_check(pkt, K, Xt, lab, "of 'truth_at'")
      r <- .C(SX_sim_cs_truth, as.integer(nx), as.integer(K), as.integer(ldt), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, as.double(if (length(pkt$knots)) pkt$knots else 0),
              as.double(pkt$theta), as.double(if (ldt) t(Xt) else 0), as.integer(m), as.double(times), as.double(tm), as.double(tau_r),
              cif = double(nx * m * K), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    }
    .sx_rc(r$rc, "truth of the simulated data")
    tr <- list(times = as.double(times), at = at, cif = aperm(array(r$cif, c(K, m, nx)), c(3L, 2L, 1L), resize = TRUE), survival = t(matrix(r$surv, m, nx)),
               rmst = r$rmst, tau_rmst = tau_r, cure = if (is.null(cu)) NULL else list(type = cu$type, fraction = as.double(r$pi)))
    dimnames(tr$cif) <- list(NULL, NULL, lab)
    rows <- .sim_pop_rows(d, at, !is.null(frc))
    if (!is.null(rows)) {
      N <- length(rows); idx <- .sim_show_times(m); mi <- length(idx)
      Xp <- X[rows, seq_len(ldt), drop = FALSE]      # the design rows used to draw the data (same column layout as the truth; with a frailty, the log frailty drawn)
      kp <- as.double(if (length(pkt$knots)) pkt$knots else 0); xp <- as.double(if (ldt) t(Xp) else 0); tp <- as.double(tr$times[idx])
      pargs <- if (!is.null(cu)) {
        Zp <- cu$Z[rows, , drop = FALSE]
        list(as.integer(N), as.integer(cu$mixture), as.integer(ldt), as.integer(cu$pz), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, kp, as.double(pkt$theta),
             xp, as.double(if (cu$pz) t(Zp) else 0), as.double(cu$g0), as.double(if (cu$pz) cu$gamma else 0), mi, tp, 0)
      } else if (has_tt && sub) list(as.integer(N), as.integer(ldt), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots,
                          kp, as.double(pkt$theta), xp, as.integer(tv$nt), as.integer(tv$type), as.double(tv$cut), as.double(tv$coef), as.double(t(tv$W[rows, , drop = FALSE])), mi, tp, 0)
      else if (has_tt) list(as.integer(N), as.integer(K), as.integer(ldt), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, kp, as.double(pkt$theta), xp, as.integer(tv$nt),
                          as.integer(tv$cause), as.integer(tv$type), as.double(tv$cut), as.double(tv$coef), as.double(t(tv$W[rows, , drop = FALSE])), mi, tp, 0)
      else if (sub) list(as.integer(N), as.integer(ldt), 0L, as.integer(sdinfo$pb), as.double(sdinfo$beta), as.double(sdinfo$p0), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots,
                           kp, as.double(pkt$theta), xp, mi, tp, 0)
      else list(as.integer(N), as.integer(K), as.integer(ldt), pkt$dist, pkt$aft, pkt$p, pkt$xoff, pkt$nknots, kp, as.double(pkt$theta), xp, mi, tp,
                as.double(.sx_ew("mul", tm, 5)), 0)      # panels of the quadrature of length tmax / 10
      tr$population <- list(routine = if (!is.null(cu)) "SX_sim_cure_truth" else if (has_tt && sub) "SX_sim_sd_tt_truth" else if (has_tt) "SX_sim_tt_truth" else if (sub) "SX_sim_sd_truth" else "SX_sim_cs_truth", rows = N, K = K, times = tp, args = pargs)
    }
  }
  SurvXSim(model_call = cl, data = d, truth = c(tr, list(latent = .sim_latent(o, fr, lab), frailty = if (is.null(fr)) NULL else fr[c("dist", "variance", "level", "shared", "cor", "type")])),
           settings = list(causes = lab, K = K, n = n, covariates = names(covariates), ties = !is.null(round), censoring = has_cens || !is.null(cx), mechanisms = cens_kinds, tt = if (has_tt) unlist(lapply(seq_len(K), function(k) if (length(tv$label[[k]])) paste0(tv$label[[k]], if (K > 1L) paste0(" (cause '", lab[k], "')") else ""))), tau = tau, seed = seed, rng = rng, baselines = vapply(seq_len(K), function(k) if (is.null(causes[[k]]$baseline)) "weibull" else causes[[k]]$baseline, ""), subdistribution = sub, plateau = if (sub) sdinfo$p0 else NA_real_, cure = if (is.null(cu)) NULL else list(type = cu$type, cured = sum(is.infinite(o$tlat))),
                           clusters = if (is.null(cid)) NULL else c(n = ncl, size_min = min(tabulate(cid)), size_max = max(tabulate(cid))), frailty = if (is.null(fr)) NULL else fr[c("dist", "variance", "level", "shared", "cor", "type")]))
}

# ---- targets (stage SIM2, slice 5b): the censoring parameter and the levels of the causes are solved by the core (sc_sim_calib); R draws the calibration
# sample with sim_surv() itself and changes the stated parameters
.sim_scale_level <- function(sp, logm) {
  if (logm == 0) return(sp)
  m <- .sx_ew("exp", logm)
  if (!is.null(sp$theta)) sp$theta[1L] <- .sx_ew("add", sp$theta[1L], logm)
  else if (identical(sp$baseline, "pwexp")) sp$rates <- .sx_ew("mul", sp$rates, m)
  else sp$rate <- .sx_ew("mul", sp$rate, m)
  sp
}
.sim_cens_scale <- function(m, lambda) {
  if (m$kind %in% c("exponential", "informative")) m$rate <- .sx_ew("mul", m$rate, lambda)
  else if (m$kind == "weibull") m$scale <- .sx_ew("mul", m$scale, .sx_ew("pow", lambda, .sx_ew("div", -1, m$shape)))
  else if (m$kind == "uniform") m$max <- .sx_ew("add", m$min, .sx_ew("div", .sx_ew("sub", m$max, m$min), lambda))
  else m$spec <- .sim_scale_level(m$spec, .sx_ew("log", lambda))
  m
}
.sim_target <- function(cl, target, n, causes, data, covariates, cor, censoring, censoring_strata, entry, cluster, frailty, cure, tau, round, truth, times, tmax, truth_at, seed, rng, separable = NULL) {
  if (!is.list(target) || !length(target) || is.null(names(target)) || length(setdiff(names(target), c("censored", "events"))))
    stop("'target' must be a list with the elements censored (the wanted censoring proportion) and/or events (the wanted shares of the causes)", call. = FALSE)
  tc <- target$censored; sh <- target$events
  if (!is.null(tc) && (!is.numeric(tc) || length(tc) != 1L || is.na(tc) || tc <= 0 || tc >= 1)) stop("'target$censored' must be one number in (0, 1)", call. = FALSE)
  if (!is.null(entry)) stop("'target' is not offered with 'entry' (delayed entry): the proportions among the observed subjects depend on the truncation as well", call. = FALSE)
  if (!is.null(censoring_strata)) stop("'target' is not offered with 'censoring_strata': one proportion does not determine one censoring parameter per group", call. = FALSE)
  if (!is.list(causes) || !length(causes)) stop("'causes' must be a list of cause specifications (a list of lists for several causes)", call. = FALSE)
  if (!is.null(causes$baseline) || !is.null(causes$rate) || !is.null(causes$formula) || !is.null(causes$theta)) causes <- list(causes)
  if (!all(vapply(causes, is.list, NA))) stop("'causes' must be a list of lists: one list of baseline, scale, formula, coef and parameters per cause", call. = FALSE)
  K <- length(causes)
  lab <- if (is.null(names(causes))) as.character(seq_len(K)) else ifelse(nzchar(names(causes)), names(causes), as.character(seq_len(K)))
  names(causes) <- lab
  if (!is.null(sh)) {
    if (K < 2L) stop("'target$events' gives the shares of several causes; there is one cause", call. = FALSE)
    if (!is.numeric(sh) || length(sh) != K || anyNA(sh) || any(!is.finite(sh)) || any(sh <= 0)) stop("'target$events' needs one positive share per cause (", paste(lab, collapse = ", "), ")", call. = FALSE)
    if (!is.null(names(sh))) { if (!setequal(names(sh), lab)) stop("the names of 'target$events' (", paste(names(sh), collapse = ", "), ") must be the causes (", paste(lab, collapse = ", "), ")", call. = FALSE); sh <- sh[lab] }
    for (k in seq_len(K)) {
      cz <- causes[[k]]
      b <- if (is.null(cz$baseline)) "weibull" else cz$baseline
      sc <- if (!is.null(cz$scale)) cz$scale else if (is.character(b) && length(b) == 1L && b %in% names(.sim_default_scale)) .sim_default_scale[[b]] else "PH"
      if (!identical(sc, "PH")) stop("'target$events' multiplies the cause-specific hazards and needs a proportional-hazards specification for every cause; cause '", lab[k], "' has scale = \"", sc, "\"", call. = FALSE)
    }
  } else if (is.null(tc)) stop("'target' needs 'censored' or 'events'", call. = FALSE)
  seed <- .resolve_seed(seed, rng)
  mech <- .sim_cens_parse(censoring)
  if (is.null(mech) && !is.null(censoring)) mech <- list(.sim_cens("dependent", spec = censoring))
  if (any(vapply(mech, is.function, NA))) stop("'target' cannot be combined with a censoring function: its parameters cannot be solved", call. = FALSE)
  random <- which(vapply(mech, function(m) m$kind != "administrative", NA))
  if (length(random) > 1L) stop("'target' solves one random censoring mechanism; ", length(random), " were given (administrative censoring may accompany it)", call. = FALSE)
  if (!length(random) && !is.null(tc)) { mech <- c(mech, list(.sim_cens("exponential", rate = 1))); random <- length(mech) }
  free <- if (length(random)) mech[[random]] else NULL
  fixed <- if (length(random)) mech[-random] else mech
  # calibration sample: drawn by sim_surv() itself under the fixed censoring only; the same seed in every iteration (common random numbers)
  N <- 200000L
  cseed <- if (is.null(seed)) sample.int(1000000L, 1L) else .seed_plus(seed, 7777L)
  cdata <- data; ccov <- covariates; ccor <- cor
  if (!is.null(covariates) && is.list(covariates) && any(vapply(covariates, function(cv) inherits(cv, "sx_simcov") && identical(cv$kind, "fixed"), NA))) {
    if (is.null(n)) stop("'covariates' needs 'n' (one positive whole number)", call. = FALSE)
    cdata <- .sim_covariates(covariates, cor, as.integer(n), cseed, rng); ccov <- NULL; ccor <- NULL
  }
  if (!is.null(cdata)) {
    if (!is.data.frame(cdata) || !nrow(cdata)) stop("'data' must be a data frame of covariates", call. = FALSE)
    if (nrow(cdata) < N) cdata <- cdata[rep(seq_len(nrow(cdata)), times = (N - 1L) %/% nrow(cdata) + 1L), , drop = FALSE]
  }
  cfr <- frailty
  if (is.list(cfr)) cfr$level <- "subject"
  logm <- double(K)
  calfix <- if (length(fixed)) fixed else list(.sim_cens("administrative", time = 1e300))
  converged <- FALSE
  for (it in seq_len(30L)) {
    cz <- stats::setNames(lapply(seq_len(K), function(k) .sim_scale_level(causes[[k]], logm[k])), lab)
    cal <- sim_surv(n = if (is.null(cdata)) N else NULL, causes = cz, data = cdata, covariates = ccov, cor = ccor, censoring = calfix, frailty = cfr, cure = cure, tau = tau, truth = FALSE, seed = cseed, rng = rng)
    d <- cal@data; m <- nrow(d)
    if (!is.null(cal@truth$latent$frailty)) d$.sx_logz <- .sx_ew("log", cal@truth$latent$frailty)
    kind <- -1L; ld <- 0L; Xc <- 0; a <- 0; b <- 0
    pk <- list(dist = 0L, aft = 0L, p = 0L, xoff = 0L, nknots = 0L, knots = 0, theta = 0)
    if (!is.null(free)) {
      if (free$kind == "uniform") { kind <- 1L; a <- free$min; b <- free$max }
      else {
        spec <- .sim_cens_spec(free, d, m, paste0("censoring mechanism (", free$kind, ")"))
        if (spec$aft) stop("'target' multiplies the censoring hazard and needs a proportional-hazards censoring specification (scale = \"PH\")", call. = FALSE)
        kind <- 0L; pk <- .sim_pack(list(spec), 0L); ld <- ncol(spec$X); if (ld) Xc <- t(spec$X)
      }
    }
    r <- .C(SX_sim_calib, as.integer(m), as.integer(K), as.double(d$time), as.integer(d$status), kind, as.integer(ld), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots,
            as.double(if (length(pk$knots)) pk$knots else 0), as.double(pk$theta), as.double(Xc), as.double(a), as.double(b), as.double(if (is.null(tc)) -1 else tc),
            as.integer(!is.null(sh)), as.double(if (is.null(sh)) 0 else sh), lambda = double(1L), prob = double(K + 1L), step = double(K), minc = double(1L), maxc = double(1L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    if (r$rc == 1L) stop("'target$censored' = ", format(tc), " cannot be reached: with these causes, 'tau', administrative censoring and cure the censoring proportion lies between ",
                         format(.sx_signif(r$minc, 3L)), " and ", format(.sx_signif(r$maxc, 3L)), " (both excluded)", call. = FALSE)
    if (r$rc == 2L) stop("'target$events' cannot be reached: a cause has no observed event under the given censoring and 'tau'", call. = FALSE)
    .sx_rc(r$rc, "calibration of the simulated data")
    if (is.null(sh) || all(.sx_cmp("lt", .sx_ew("abs", r$step), 0.002))) { converged <- TRUE; break }
    logm <- .sx_ew("add", logm, r$step)
  }
  if (!converged) stop("'target$events' was not reached within 30 iterations; check that the shares are compatible with the causes", call. = FALSE)
  if (!is.null(free)) { free2 <- if (is.null(tc)) free else .sim_cens_scale(free, r$lambda); mech <- c(fixed, list(free2)) }
  causes <- stats::setNames(lapply(seq_len(K), function(k) .sim_scale_level(causes[[k]], logm[k])), lab)
  out <- sim_surv(n = n, causes = causes, data = data, covariates = covariates, cor = cor, censoring = if (length(mech)) mech else NULL, cluster = cluster, frailty = frailty, cure = cure,
                  tau = tau, round = round, separable = separable, truth = truth, times = times, tmax = tmax, truth_at = truth_at, seed = seed, rng = rng)
  out@settings$target <- list(censored = tc, events = sh, population = r$prob, multipliers = if (is.null(sh)) NULL else stats::setNames(.sx_ew("exp", logm), lab),
                              censoring = if (is.null(tc)) NULL else free2, causes = causes, draws = m)
  out@model_call <- cl
  out
}

# ---- cure (stage SIM2, slice 5): the draws are made by the core (sc_sim_cure); R reads the specification and lays the matrices out ----
.sim_cure_parse <- function(cure, causes, K, data, n) {
  if (!is.list(cure)) stop("'cure' must be a list: list(type = \"mixture\" or \"nonmixture\", fraction = , formula = , coef = )", call. = FALSE)
  bad <- setdiff(names(cure), c("type", "fraction", "formula", "coef"))
  if (length(bad) || (length(cure) && is.null(names(cure)))) stop("'cure': unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are type, fraction, formula, coef", call. = FALSE)
  type <- if (is.null(cure$type)) "mixture" else cure$type
  if (!is.character(type) || length(type) != 1L || !type %in% c("mixture", "nonmixture")) stop("'cure$type' must be \"mixture\" or \"nonmixture\"", call. = FALSE)
  f <- cure$fraction
  if (!is.numeric(f) || length(f) != 1L || is.na(f) || f <= 0 || f >= 1) stop("'cure$fraction' must be one number in (0, 1): the cured fraction when every covariate of the cure formula is zero", call. = FALSE)
  if (K != 1L) stop("'cure' needs exactly one cause (the latency of the event of the uncured); ", K, " causes were given", call. = FALSE)
  if (any(vapply(causes, function(cz) isTRUE(cz$scale %in% c("cif", "cif_conditional", "subdistribution")), NA))) stop("'cure' is not offered with scale = \"cif\", \"cif_conditional\" or \"subdistribution\": the latency of a cure model is a hazard specification", call. = FALSE)
  zs <- .sim_spec(list(baseline = "exponential", rate = 1, formula = cure$formula, coef = cure$coef), data, n, "'cure'")
  list(type = type, mixture = as.integer(type == "mixture"), g0 = .sx_ew("logit", as.double(f)), Z = zs$X, pz = zs$p, gamma = zs$theta[-1L], formula = cure$formula)
}
.sim_cure_z <- function(cu, at, nx, data) {
  if (cu$pz == 0L) return(matrix(0, nx, 0L))
  m <- stats::model.matrix(cu$formula, if (ncol(at)) at else data.frame(.r = 1L))
  m <- m[, colnames(m) != "(Intercept)", drop = FALSE]
  if (ncol(m) != cu$pz) stop("'truth_at' does not give the covariate columns of the cure formula (a factor level may be missing)", call. = FALSE)
  m
}

# ---- clusters and frailty (stage SIM2, slice 4): the draws are made by the core (sc_sim_frailty); R lays the columns out ----
.sim_cluster_dims <- function(cluster) {
  if (length(cluster) != 2L || anyNA(cluster) || any(!is.finite(cluster)) || any(cluster < 1) || any(cluster != base::round(cluster)))
    stop("'cluster' must be two positive whole numbers: the number of clusters and the size of each", call. = FALSE)
  as.numeric(cluster)
}
.sim_has_informative <- function(x) if (inherits(x, "sx_simcens")) identical(x$kind, "informative") else if (is.list(x)) any(vapply(x, .sim_has_informative, NA)) else FALSE
.sim_frailty <- function(frailty, cid, n, K, seed) {
  if (!is.list(frailty)) stop("'frailty' must be a list: list(dist = \"gamma\" or \"lognormal\", variance = , level = \"cluster\" or \"subject\", shared_across_causes = TRUE, cor = NULL, type = \"conditional\")", call. = FALSE)
  bad <- setdiff(names(frailty), c("dist", "variance", "level", "shared_across_causes", "cor", "type"))
  if (length(bad) || (length(frailty) && is.null(names(frailty)))) stop("'frailty': unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are dist, variance, level, shared_across_causes, cor, type", call. = FALSE)
  type <- if (is.null(frailty$type)) "conditional" else frailty$type
  if (!is.character(type) || length(type) != 1L || !type %in% c("conditional", "marginal")) stop("'frailty$type' must be \"conditional\" or \"marginal\"", call. = FALSE)
  dist <- if (is.null(frailty$dist)) "gamma" else frailty$dist
  if (!is.character(dist) || length(dist) != 1L || !dist %in% c("gamma", "lognormal")) stop("'frailty$dist' must be \"gamma\" or \"lognormal\"", call. = FALSE)
  v <- frailty$variance
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || !is.finite(v) || v <= 0) stop("'frailty$variance' must be one positive number (the variance of the frailty, whose mean is one)", call. = FALSE)
  level <- if (is.null(frailty$level)) if (is.null(cid)) "subject" else "cluster" else frailty$level
  if (!is.character(level) || length(level) != 1L || !level %in% c("cluster", "subject")) stop("'frailty$level' must be \"cluster\" or \"subject\"", call. = FALSE)
  if (level == "cluster" && is.null(cid)) stop("'frailty' at the level of the cluster needs 'cluster' (c(number of clusters, size) or a formula); use level = \"subject\" for one frailty per subject", call. = FALSE)
  sh <- if (is.null(frailty$shared_across_causes)) TRUE else frailty$shared_across_causes
  if (!is.logical(sh) || length(sh) != 1L || is.na(sh)) stop("'frailty$shared_across_causes' must be TRUE or FALSE", call. = FALSE)
  if (K == 1L) sh <- TRUE
  if (type == "marginal") {
    if (dist != "gamma") stop("'frailty$type' = \"marginal\" (the marginal cumulative incidence is kept) is defined for the gamma cluster effect: use dist = \"gamma\"", call. = FALSE)
    if (level != "cluster") stop("'frailty$type' = \"marginal\" is a dependence within clusters: give 'cluster' (with one subject per effect there is nothing to depend on)", call. = FALSE)
    if (!is.null(frailty$shared_across_causes) || !is.null(frailty$cor)) stop("'frailty$shared_across_causes' and 'frailty$cor' are not used with type = \"marginal\": one cluster effect acts on the cumulative incidence of the first cause", call. = FALSE)
    sh <- TRUE
  }
  m <- if (sh) 1L else K
  R <- NULL; cr <- frailty$cor
  if (!is.null(cr)) {
    if (sh) stop("'frailty$cor' is the correlation between the frailties of different causes: it needs shared_across_causes = FALSE and more than one cause", call. = FALSE)
    if (is.numeric(cr) && length(cr) == 1L) { if (is.na(cr) || cr <= -1 || cr >= 1) stop("'frailty$cor' must be a number in (-1, 1) or a correlation matrix", call. = FALSE); R <- matrix(cr, K, K); diag(R) <- 1 }
    else if (is.matrix(cr) && is.numeric(cr) && all(dim(cr) == K)) R <- cr
    else stop("'frailty$cor' must be a number in (-1, 1) or a ", K, " x ", K, " correlation matrix", call. = FALSE)
    R <- as.double(t(R))
  }
  nu <- if (level == "cluster") max(cid) else n
  r <- .with_seed(seed, .C(SX_sim_frailty, as.integer(nu), as.integer(m), as.integer(dist == "lognormal"), as.double(v), as.integer(!is.null(R)), as.double(if (is.null(R)) 0 else R),
                           as.double(if (is.null(seed)) 0 else seed), as.integer(!.seed_core(seed)), out = double(nu * m), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  if (identical(as.integer(r$rc), -2L)) stop("the frailty specification was refused: 'frailty$cor' must be a symmetric positive definite correlation matrix with unit diagonal", call. = FALSE)
  .sx_rc(r$rc, "draw of frailties")
  M <- matrix(r$out, nu, m, byrow = TRUE)
  list(lz = if (level == "cluster") M[cid, , drop = FALSE] else M, dist = dist, variance = v, level = level, shared = sh, cor = if (is.null(R)) NULL else matrix(R, K, K), type = type)
}
# additive hazards h0(t) + beta'x must not be negative for any row (checked by the core)
.sim_additive_check <- function(pk, K, X, lab, where) {
  r <- .C(SX_sim_additive_check, as.integer(nrow(X)), as.integer(K), as.integer(ncol(X)), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, as.double(if (length(pk$knots)) pk$knots else 0),
          as.double(pk$theta), as.double(if (ncol(X)) t(X) else 0), bad = integer(1L), cause = integer(1L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "check of the additive hazards")
  if (r$bad > 0L) stop("cause '", lab[r$cause], "': the additive hazard h0(t) + beta'x is negative for row ", r$bad, " ", where, " (beta'x must not be below minus the smallest baseline hazard, which is 0 for a Weibull of shape other than 1, a decreasing Gompertz and a spline)", call. = FALSE)
}
# the log frailty enters the log hazard as one extra covariate with coefficient one (proportional-hazards scale only)
.sim_spec_frailty <- function(sp, lz, what) {
  if (sp$aft || isTRUE(sp$link > 0L)) stop(what, ": the frailty multiplies the hazard and needs a proportional-hazards baseline (exponential, weibull, gompertz, rp or pwexp with scale = \"PH\")", call. = FALSE)
  sp$X <- cbind(sp$X, lz); sp$theta <- append(sp$theta, 1, after = 1L + sp$p); sp$p <- sp$p + 1L
  sp
}
.sim_latent <- function(o, fr, lab) {
  l <- data.frame(event = o$tlat, censoring = o$clat)
  if (!is.null(fr)) { z <- .sx_ew("exp", fr$lz); if (fr$shared) l$frailty <- z[, 1L] else for (k in seq_along(lab)) l[[paste0("frailty_", lab[k])]] <- z[, k] }
  l
}

.sim_pct <- function(k, n) paste0(format(.sx_signif(.sx_ew("mul", .sx_ew("div", as.double(k), n), 100), 3L), trim = TRUE), "%")
.sim_cens_text <- function(m) {
  f <- function(v) format(.sx_signif(v, 4L), trim = TRUE)
  switch(m$kind, exponential = paste0("exponential, rate ", f(m$rate)), informative = paste0("informative, rate ", f(m$rate)),
         weibull = paste0("Weibull, shape ", f(m$shape), ", scale ", f(m$scale)), uniform = paste0("uniform on (", f(m$min), ", ", f(m$max), ")"),
         paste0("covariate-dependent, ", if (!is.null(m$spec$theta)) paste0("location ", f(m$spec$theta[1L])) else paste0("rate ", f(if (!is.null(m$spec$rate)) m$spec$rate else m$spec$rates[1L]))))
}
.sim_target_line <- function(tg) {
  if (is.null(tg)) return(NULL)
  paste0("Target: ", paste(c(if (!is.null(tg$censored)) paste0("censored ", format(.sx_ew("mul", tg$censored, 100)), "% (solved censoring: ", .sim_cens_text(tg$censoring), ")"),
                             if (!is.null(tg$events)) paste0("shares ", paste(format(tg$events, trim = TRUE), collapse = ":"), " (hazard multipliers: ", paste0(names(tg$multipliers), " ", format(.sx_signif(tg$multipliers, 4L), trim = TRUE), collapse = ", "), ")")), collapse = "; "))
}
# target against the population value of the solution and the sample
.sim_target_table <- function(x) {
  tg <- x@settings$target; lab <- x@settings$causes; K <- x@settings$K
  tb <- as.double(table(factor(x@data$status, levels = c(0L, seq_len(K))))); n <- nrow(x@data)
  pct <- function(v) .sx_signif(.sx_ew("mul", v, 100), 3L)
  samp <- .sx_ew("div", tb, n)
  out <- data.frame(quantity = "censored (%)", target = if (is.null(tg$censored)) NA_real_ else pct(tg$censored), population = pct(tg$population[1L]), sample = pct(samp[1L]))
  if (!is.null(tg$events)) {
    share <- function(v) .sx_ew("div", v, .sx_reduce("sum", v))
    out <- rbind(out, data.frame(quantity = paste0("share of '", lab, "' among events (%)"), target = pct(share(as.double(tg$events))), population = pct(share(tg$population[-1L])), sample = pct(share(samp[-1L]))))
  }
  out
}
# rows of the truth grid shown by summary()
.sim_show_times <- function(L) { idx <- unique(c(L %/% 4L, L %/% 2L, (3L * L) %/% 4L) + 1L); idx[idx <= L] }
# subjects of the data with the covariate values of row i of 'at' (every subject when 'at' has no column)
.sim_match <- function(d, at, i) { sel <- rep(TRUE, nrow(d)); for (v in names(at)) if (v %in% names(d)) sel <- sel & as.character(d[[v]]) == as.character(at[[v]][i]); sel }
# The truth of the whole population is wanted when the data carry a frailty, or when a row of the truth is matched by fewer than 30 subjects
# (continuous covariates). The population is represented by at most 20000 covariate rows, equally spaced among those of the data.
.sim_pop_rows <- function(d, at, frail) {
  n <- nrow(d)
  if (!frail && (!ncol(at) || all(vapply(seq_len(min(3L, nrow(at))), function(i) sum(.sim_match(d, at, i)) >= 30L, NA)))) return(NULL)
  if (n <= 20000L) seq_len(n) else ((seq_len(20000L) - 1L) * as.double(n)) %/% 20000L + 1L
}
# mean over the covariate rows of the conditional cumulative incidence (m times x K causes), computed by the core
.sim_population_cif <- function(pop) {
  N <- pop$rows; K <- pop$K; m <- length(pop$times)
  buf <- c(list(cif = double(if (pop$routine == "SX_sim_cure_truth") 0L else N * m * K)), if (startsWith(pop$routine, "SX_sim_dcif")) list(plateau = double(N * K)),
           if (pop$routine == "SX_sim_cure_truth") list(pi = double(N)), list(surv = double(N * m), rmst = double(N)), if (startsWith(pop$routine, "SX_sim_dcif")) list(bad = 0L), list(rc = 0L))
  if (pop$routine == "SX_sim_cure_truth") buf$cif <- NULL
  r <- do.call(".C", c(list(.sx_routine(pop$routine)), pop$args, buf, list(NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "truth of the population")
  v <- if (pop$routine == "SX_sim_cure_truth") array(.sx_ew("complement", r$surv), c(1L, m, N)) else array(r$cif, c(K, m, N))
  out <- matrix(0, m, K)
  for (j in seq_len(m)) for (k in seq_len(K)) out[j, k] <- .sx_reduce("mean", v[k, j, ])
  out
}
# Aalen-Johansen estimate of the subjects 'ds' at the times 'at_times' (NA after their last follow-up time), one vector per cause
.sim_aj <- function(ds, at_times, K) {
  fit <- if (is.null(ds$entry)) aj(Event(time, status) ~ 1, ds) else aj(Event(time, status, entry = entry) ~ 1, ds)
  est <- stats::predict(fit, times = at_times)
  beyond <- .sx_cmp("gt", at_times, max(ds$time))
  lapply(seq_len(K), function(k) { e <- est[[paste0("cif.", k)]]; e <- if (is.null(e)) rep(NA_real_, length(at_times)) else .sx_signif(e, 3L); e[beyond] <- NA_real_; e })
}
# true cumulative incidence of the whole population (marginal over covariates and frailty) against the Aalen-Johansen estimate of all subjects
.sim_pop_table <- function(x) {
  pop <- x@truth$population; if (is.null(pop)) return(NULL)
  K <- pop$K; tru <- .sim_population_cif(pop)
  if (!is.null(x@settings$interval)) return(do.call(rbind, lapply(seq_len(K), function(k) data.frame(cause = x@settings$causes[k], time = .sx_signif(pop$times, 3L), truth = .sx_signif(tru[, k], 3L)))))
  est <- .sim_aj(x@data, pop$times, K)
  do.call(rbind, lapply(seq_len(K), function(k) data.frame(cause = x@settings$causes[k], time = .sx_signif(pop$times, 3L), truth = .sx_signif(tru[, k], 3L), sample = est[[k]])))
}
# true cumulative incidence at three times (rows of the truth grid) against the Aalen-Johansen estimate of the subjects with the same covariate values
.sim_cif_table <- function(x) {
  tr <- x@truth; if (is.null(tr$cif)) return(NULL)
  idx <- .sim_show_times(length(tr$times))
  at <- tr$at; d <- x@data; K <- x@settings$K; res <- NULL
  for (i in seq_len(min(3L, nrow(tr$survival)))) {
    if (!is.null(x@settings$interval)) {
      for (k in seq_len(K)) res <- rbind(res, data.frame(row = i, cause = x@settings$causes[k], time = .sx_signif(tr$times[idx], 3L), truth = .sx_signif(tr$cif[i, idx, k], 3L)))
      next
    }
    sel <- .sim_match(d, at, i)
    est <- if (sum(sel) >= 30L) .sim_aj(d[sel, , drop = FALSE], tr$times[idx], K) else rep(list(rep(NA_real_, length(idx))), K)
    for (k in seq_len(K)) res <- rbind(res, data.frame(row = i, cause = x@settings$causes[k], time = .sx_signif(tr$times[idx], 3L), truth = .sx_signif(tr$cif[i, idx, k], 3L), sample = est[[k]], n = sum(sel)))
  }
  res
}
# ---- interval censoring (stage SIM3, slice 3): the examinations are drawn and applied by the core (sc_sim_interval); R lays the columns out ----
.sim_interval_parse <- function(interval, entry, round, target, data, covariates) {
  if (!is.list(interval) || !length(interval) || is.null(names(interval))) stop("'interval' must be a list: list(visits = , miss = 0, jitter = 0)", call. = FALSE)
  if (length(bad <- setdiff(names(interval), c("visits", "miss", "jitter")))) stop("'interval': unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are visits, miss, jitter", call. = FALSE)
  v <- interval$visits
  if (!is.numeric(v) || !length(v) || anyNA(v) || any(!is.finite(v)) || any(v <= 0) || is.unsorted(v, strictly = TRUE)) stop("'interval$visits' (the scheduled examination times) must be increasing positive numbers", call. = FALSE)
  miss <- if (is.null(interval$miss)) 0 else interval$miss
  if (!is.numeric(miss) || length(miss) != 1L || is.na(miss) || miss < 0 || miss >= 1) stop("'interval$miss' (the probability that an examination is missed) must be one number in [0, 1)", call. = FALSE)
  jit <- if (is.null(interval$jitter)) 0 else interval$jitter
  if (!is.numeric(jit) || length(jit) != 1L || is.na(jit) || !is.finite(jit) || jit < 0) stop("'interval$jitter' (the standard deviation of the examination times about the schedule) must be one number, zero or more", call. = FALSE)
  if (!is.null(entry)) stop("'interval' is not offered with 'entry': Interval() outcomes carry no entry time, so no model of the package could allow for the truncation", call. = FALSE)
  if (!is.null(round)) stop("'interval' is not offered with 'round': the examination times already group the event times (choose them in 'interval$visits')", call. = FALSE)
  if (!is.null(target)) stop("'target' is not offered with 'interval': the proportions it solves are those of right-censored data, and the examinations change them", call. = FALSE)
  nm <- if (!is.null(data)) names(data) else names(covariates)
  if (length(used <- intersect(nm, c("left", "right")))) stop("with 'interval' the columns \"left\" and \"right\" hold the outcome; rename the covariate(s) ", paste0("'", used, "'", collapse = ", "), call. = FALSE)
  list(visits = as.double(v), miss = as.double(miss), jitter = as.double(jit))
}
.sim_interval_apply <- function(out, iv) {
  d <- out@data; n <- nrow(d); lat <- out@truth$latent
  seed <- .seed_plus(out@settings$seed, 3L)
  r <- .with_seed(seed, .C(SX_sim_interval, as.integer(n), length(iv$visits), iv$visits, iv$miss, iv$jitter, as.double(out@settings$tau), as.double(lat$event), as.double(lat$censoring), as.integer(d$status),
                           as.double(if (is.null(seed)) 0 else seed), as.integer(!.seed_core(seed)), left = double(n), right = double(n), status = integer(n), nexam = integer(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(r$rc, "interval censoring of the simulated data")
  out@data <- cbind(data.frame(left = r$left, right = r$right, status = r$status), d[, setdiff(names(d), c("time", "status")), drop = FALSE])
  found <- .sx_cmp("lt", r$right, Inf)
  out@settings$interval <- c(iv, list(left_censored = sum(found & !.sx_cmp("gt", r$left, 0)), between = sum(found & .sx_cmp("gt", r$left, 0)), right_censored = sum(!found),
                                      uninformative = sum(!found & !.sx_cmp("gt", r$left, 0)), examinations = .sx_reduce("mean", as.double(r$nexam))))
  out
}
.sim_interval_lines <- function(iv, K) {
  f <- function(v) format(.sx_signif(v, 4L), trim = TRUE)
  m <- length(iv$visits)
  c(paste0("Interval censoring: ", m, " scheduled examination(s)", if (m == 1L) paste0(" at ", f(iv$visits), " (current status)") else paste0(" from ", f(iv$visits[1L]), " to ", f(iv$visits[m])),
           ", missed with probability ", f(iv$miss), ", jitter (sd) ", f(iv$jitter), "; ", f(iv$examinations), " attended on average"),
    paste0("Observed: ", iv$between, " between two examinations, ", iv$left_censored, " before the first one attended, ", iv$right_censored, " right-censored",
           if (iv$uninformative) paste0(" (", iv$uninformative, " without any examination: no information, dropped by the model functions)") else "", "; outcome Interval(left, right",
           if (K > 1L) ", cause = status", ")"))
}

# one row per subject: the data themselves, or the last interval of every subject when covariates change over follow-up
.sim_subjects <- function(x) {
  d <- x@data
  if (is.null(x@settings$time_covariates)) return(d)
  d <- d[!duplicated(d$id, fromLast = TRUE), , drop = FALSE]
  d$time <- d$stop
  d
}
.sim_lines <- function(x) {
  s <- x@settings; d <- .sim_subjects(x); tb <- table(factor(d$status, levels = c(0L, seq_len(s$K))))
  # administrative censoring is named after the list of random mechanisms
  random <- s$mechanisms[!startsWith(as.character(s$mechanisms), "administrative")]
  cens <- if (length(random)) paste0(if (any(grepl("informative", random))) "censoring (" else "independent censoring (", paste(random, collapse = ", "), ")") else if (is.null(s$mechanisms) && s$censoring) "independent censoring" else "no random censoring"
  c(paste0("Simulated survival data: ", s$n, " subjects, ", s$K, if (s$K == 1L) " cause" else " causes", " (", paste(s$causes, collapse = ", "), "), ",
           cens, if (is.finite(s$tau)) paste0(", administrative censoring at ", format(s$tau)) else ""),
    paste0("Baselines: ", paste(s$baselines, collapse = ", "), if (!is.null(s$cif_model)) paste0("; model of the cumulative incidence (", s$cif_model, ")") else if (isTRUE(s$subdistribution)) paste0("; proportional subdistribution hazard for '", s$causes[1L], "' (plateau of the baseline ", format(s$plateau), ")") else ""),
    if (!is.null(s$entry)) paste0("Delayed entry (left truncation, ", s$entry, "): ", s$n, " observed subjects, ", s$discarded, " discarded and redrawn (", s$generated, " drawn up to the last one observed)"),
    if (!is.null(s$clusters)) paste0("Clusters: ", s$clusters[["n"]], " (size ", if (s$clusters[["size_min"]] == s$clusters[["size_max"]]) s$clusters[["size_min"]] else paste0(s$clusters[["size_min"]], " to ", s$clusters[["size_max"]]), ")"),
    if (!is.null(s$tt)) paste0("Time-varying effects", if (is.null(s$cif_model)) " on the hazard: " else ": ", paste(s$tt, collapse = ", ")),
    if (!is.null(s$cure)) paste0("Cure model (", s$cure$type, "): ", s$cure$cured, " subject(s) are cured (never fail); the stored truth is the survival function of the population, with the cured fraction in truth$cure"),
    s$origin,
    if (!is.null(s$trial)) .sim_trial_lines(s$trial),
    if (identical(s$frailty$type, "marginal")) paste0("Clustered outcomes: gamma cluster effect of variance ", format(s$frailty$variance), " on the cumulative incidence of cause '", s$causes[1L], "'; the marginal model is kept, so the stored truth is marginal"),
    if (!is.null(s$frailty) && !identical(s$frailty$type, "marginal")) paste0("Frailty: ", s$frailty$dist, " with mean 1 and variance ", format(s$frailty$variance), ", one per ", s$frailty$level, if (length(s$causes) > 1L) (if (s$frailty$shared) ", shared by the causes" else ", one per cause") else "", "; the stored truth is conditional on a frailty of one"),
    if (!is.null(s$mechanisms) && any(grepl("informative", s$mechanisms))) "Warning: informative censoring (it depends on the frailty of the event): estimators that assume independent censoring are biased on these data",
    if (!is.null(s$interval)) .sim_interval_lines(s$interval, s$K),
    if (!is.null(s$discrete)) paste0("Discrete time: ", length(s$discrete$breaks) - 1L, " intervals up to ", format(s$discrete$breaks[length(s$discrete$breaks)]),
                                     "; within an interval the competing event '", s$causes[2L], "' precedes '", s$causes[1L], "'; event times are the ends of the intervals"),
    if (!is.null(s$time_covariates)) paste0("Time-varying covariates: ", paste(s$time_covariates, collapse = ", "), "; one row per subject and interval (", nrow(x@data), " rows), response Event(stop, status, entry = start)"),
    .sim_sep_line(x@truth$separable),
    if (length(s$covariates)) paste0("Covariates drawn: ", paste(s$covariates, collapse = ", "), if (isTRUE(s$ties)) "; times rounded (ties)" else ""),
    paste0(if (is.null(s$interval)) "Events: " else "Detected events: ", paste0(s$causes, " ", tb[-1L], " (", .sim_pct(tb[-1L], s$n), ")", collapse = ", "), "; censored ", tb[[1L]], " (", .sim_pct(tb[[1L]], s$n), ")"),
    .sim_target_line(s$target),
    .sim_marker_line(s$marker),
    if (!is.null(x@truth$cif)) paste0("Truth stored: cumulative incidence", if (is.null(x@truth$rmst)) " and survival at " else ", survival and restricted mean at ", nrow(x@truth$survival), " covariate row(s), ", length(x@truth$times), " times", if (!is.null(x@truth$mcse)) paste0("; by Monte Carlo over covariate histories (largest standard error ", format(.sx_signif(x@truth$mcse, 2L)), ")")))
}
S7::method(print, SurvXSim) <- function(x, ...) { cat(.sim_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXSim) <- function(object, ...) {
  cat(.sim_lines(object), sep = "\n")
  subj <- .sim_subjects(object)
  tm <- subj$time[subj$status > 0L]
  if (length(tm)) cat("Observed event times: median ", format(.sx_signif(stats::median(tm), 4L)), ", range ", format(.sx_signif(min(tm), 4L)), " to ", format(.sx_signif(max(tm), 4L)), "\n", sep = "")
  if (!is.null(object@settings$target)) { cat("\nTarget against the solved population value and this sample:\n"); print(.sim_target_table(object), row.names = FALSE) }
  one <- object; one@data <- subj
  ct <- .sim_cif_table(one)
  ic <- !is.null(object@settings$interval)
  if (!is.null(ct)) {
    cat(if (ic) "\nTrue cumulative incidence at the covariate row (no sample estimate here for interval-censored times; fit turnbull(), parsurv() or directcif()):\n"
        else "\nCumulative incidence: truth at the covariate row, and Aalen-Johansen estimate of the n subjects with those covariate values (NA: fewer than 30, or after their follow-up):\n")
    if (ncol(object@truth$at)) { at <- object@truth$at[seq_len(max(ct$row)), , drop = FALSE]; print(data.frame(row = seq_len(nrow(at)), at, check.names = FALSE), row.names = FALSE) }
    print(ct, row.names = FALSE)
  }
  pt <- .sim_pop_table(object)
  if (!is.null(pt)) {
    N <- object@truth$population$rows
    cat("\nCumulative incidence of the whole population: truth averaged over ", N, " covariate rows", if (identical(object@settings$frailty$type, "conditional")) " and their frailties" else "",
        if (ic) ":\n" else paste0(", and Aalen-Johansen estimate of all ", nrow(object@data), " subjects (consistent when censoring and entry do not depend on the covariates or the frailty):\n"), sep = "")
    print(pt, row.names = FALSE)
  }
  sp <- object@truth$separable
  if (!is.null(sp)) {
    cat("\nSeparable effects (truth): cumulative incidence of '", sp$cause, "' under (a_Y, a_D), total effect, direct effect (a_D = 0) and indirect effect (a_Y = 1):\n", sep = "")
    print(.sim_sep_table(sp), row.names = FALSE)
  }
  .sim_marker_print(object)
  invisible(object)
}
S7::method(plot, SurvXSim) <- function(x, ...)
  stop("plot() is not defined for the result of sim_surv(), which holds data and the truth of the generating model; draw an estimate of the data ",
       "(plot(km()), cif_plot() of aj() or of a fitted model) and compare it with the truth in x@truth", call. = FALSE)
S7::method(as.data.frame, SurvXSim) <- function(x, ...) x@data
