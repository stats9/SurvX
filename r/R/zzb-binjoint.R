# cifreg_binom(exposure = ): joint direct regression of the cumulative incidences of all causes at one or several times (Tanaka & Scheike 2026,
# Biometrics 82(3), ujag160; ADR-044). Documented with cifreg_binom() (zzb-binreg.R); the computation is sc_binjoint_fit (binjoint.hpp).

.joint_codes <- c(RR = 0L, OR = 1L, SHR = 2L)
.joint_names <- c(RR = "risk ratio", OR = "odds ratio", SHR = "subdistribution hazard ratio")

# the exposure as codes 0..K (0: the first level, the reference) for the rows used by the model
.joint_exposure <- function(exposure, data, f) {
  if (!is.character(exposure) || length(exposure) != 1L || is.na(exposure)) stop("exposure must be the name of one column of data", call. = FALSE)
  x <- .sx_column(exposure, data, "exposure", "cifreg_binom")
  if (exposure %in% all.vars(stats::delete.response(f$terms)))
    stop("exposure = '", exposure, "' is also in the formula; the formula holds the other covariates only (~ 1 without any)", call. = FALSE)
  na <- attr(f$mf, "na.action")
  if (length(x) != length(f$time) + length(na)) stop("exposure ('", exposure, "') does not have one value per row of data", call. = FALSE)
  if (length(na)) x <- x[-na]
  if (anyNA(x)) stop("exposure ('", exposure, "') has missing values in the rows used by the model", call. = FALSE)
  if (is.numeric(x) && length(unique(x)) > 2L)
    stop("exposure ('", exposure, "') is numeric with more than two values: it must be categorical; use factor() or cut() for groups", call. = FALSE)
  x <- if (is.factor(x)) droplevels(x) else factor(x)
  if (nlevels(x) < 2L) stop("exposure ('", exposure, "') has one value only in the rows used by the model", call. = FALSE)
  list(codes = as.integer(x) - 1L, levels = levels(x))
}

# the design of the effect of the exposure: an intercept and the effect modifiers
.joint_modifiers <- function(modifiers, data, f, exposure) {
  n <- length(f$time)
  if (is.null(modifiers)) return(list(E = matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)")), terms = NULL, xlevels = NULL, contrasts = NULL, text = NULL))
  if (!inherits(modifiers, "formula") || length(modifiers) != 2L) stop("modifiers must be a one-sided formula such as ~ age + sex", call. = FALSE)
  txt <- paste(deparse(modifiers[[2L]], width.cutoff = 500L), collapse = "")
  if (any(c("strata", "cluster", "offset", "tt", "frailty") %in% all.names(modifiers[[2L]])))
    stop("modifiers (", txt, "): strata(), cluster(), offset(), tt() and frailty() are not allowed", call. = FALSE)
  if (exposure %in% all.vars(modifiers)) stop("modifiers (", txt, "): the exposure cannot modify its own effect", call. = FALSE)
  X <- .fg_cens_covariates(modifiers, data, f, "modifiers", "effect modifiers")$X
  mf <- stats::model.frame(modifiers, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  list(E = .binreg_design(X), terms = tt, xlevels = stats::.getXlevels(tt, mf), contrasts = attr(stats::model.matrix(tt, mf), "contrasts"), text = txt)
}

.joint_fit <- function(cl, f, data, times, exposure, effect, modifiers, constant, censoring, censoring_strata, weights, variance, max_iter, tol, threads) {
  if (!is.null(f$offset))
    stop("offset() is not available with exposure: the formula describes the polytomous log-odds product, not the risk of a cause, ",
         "so that a known term on the scale of the risk cannot be added to it", call. = FALSE)
  n <- length(f$time)
  ex <- .joint_exposure(exposure, data, f)
  md <- .joint_modifiers(modifiers, data, f, exposure)
  J <- max(f$status); L <- length(ex$levels); M <- length(times)
  if (J < 1L) stop("cifreg_binom: no event in the data", call. = FALSE)
  if (is.null(effect)) effect <- "RR"
  if (!is.character(effect) || anyNA(effect) || !all(effect %in% names(.joint_codes))) stop("effect must be \"RR\", \"OR\" or \"SHR\"", call. = FALSE)
  if (!length(effect) %in% c(1L, J)) stop("effect must have one value, or one for each of the ", J, " causes", call. = FALSE)
  effect <- rep_len(effect, J)
  ind <- vapply(seq_len(L - 1L), function(a) as.double(ex$codes == a), double(n))
  dim(ind) <- c(n, L - 1L); colnames(ind) <- paste0(exposure, ex$levels[-1L])
  .sx_check_collinear(cbind(f$X, ind), "covariates and exposure")
  Z <- .binreg_design(f$X)
  weights <- .fg_weights(weights, f, n)
  cg <- .fg_cens_groups(censoring_strata, data, f)
  cz <- .fg_cens_covariates(censoring, data, f)
  # every cause needs an event in every level: by every time, or by the last one when the effect is common to the times
  used <- if (is.null(weights)) rep(TRUE, n) else weights > 0
  for (m in if (constant) M else seq_len(M)) for (j in seq_len(J)) {
    lack <- setdiff(seq_len(L) - 1L, ex$codes[used & f$status == j & f$time <= times[m]])
    if (length(lack) == L) stop("cifreg_binom: no event of cause ", j, " up to time ", format(times[m]), call. = FALSE)
    if (length(lack))
      stop("cifreg_binom: no event of cause ", j, " up to time ", format(times[m]), " with ", exposure, " = '", ex$levels[lack[1L] + 1L],
           "': the effect of the exposure on this cause has no finite estimate; use a later time or join levels", call. = FALSE)
  }
  r <- .joint_core(f$time, f$status, ex$codes, J, L, times, constant, effect, md$E, Z, weights, cg$codes, cz$X, f$cluster, max_iter, tol, threads)
  ix <- .joint_index(J, exposure, ex$levels, times, constant, effect, colnames(md$E), colnames(Z))
  nm <- ix$name
  dimnames(r$vcov_robust) <- dimnames(r$vcov_analytic) <- list(nm, nm)
  xl <- c(f$xlevels, stats::setNames(list(ex$levels), exposure), md$xlevels[setdiff(names(md$xlevels), names(f$xlevels))])
  BinRegJointFit(model_call = cl, settings = .sx_settings(drop = c("link", "cause")), terms = f$terms, xlevels = xl, contrasts = f$contrasts,
                 coefficients = stats::setNames(r$coef, nm), vcov = if (variance == "analytic") r$vcov_analytic else r$vcov_robust, loglik = NA_real_, n = n,
                 nevent = r$n_events[M, ], iterations = r$iterations, converged = r$converged, flags = r$flags, time = f$time, status = f$status, X = Z,
                 times = times, constant = constant, K = J, effect = effect, exposure = exposure, exposure_levels = ex$levels, exposure_codes = ex$codes,
                 E = md$E, modifiers = md$text, modifier_terms = md$terms, modifier_xlevels = md$xlevels, modifier_contrasts = md$contrasts, index = ix, events = r$n_events,
                 constancy = if (!constant && M > 1L) data.frame(cause = c(as.character(seq_len(J)), "all"), statistic = r$const[, 1L], df = as.integer(r$const[, 2L]), p.value = r$const[, 3L]),
                 variance = variance, vcov_robust = r$vcov_robust, vcov_analytic = r$vcov_analytic, weights = weights, cluster = f$cluster, cens_group = cg$codes,
                 cens_levels = cg$levels, cens_text = cg$text, cens_z = if (!is.null(cz)) cz$X, cens_formula = if (!is.null(cz)) cz$text,
                 cens_coefficients = r$cens_coefficients, cens_vcov = r$cens_vcov, ipcw = r$ipcw, threads = threads)
}

# what every coefficient is, in the order of the core: the effects (set, cause, level, modifier), then the nuisance coefficients (time, cause, covariate)
.joint_index <- function(J, exposure, levels, times, constant, effect, en, zn) {
  L <- length(levels); M <- length(times); S <- if (constant) 1L else M; pe <- length(en); q <- length(zn)
  a <- expand.grid(l = seq_len(pe), a = seq_len(L - 1L), j = seq_len(J), m = seq_len(S))
  b <- expand.grid(l = seq_len(q), j = seq_len(J), m = seq_len(M))
  at <- paste0(" (t=", times, ")")
  tb <- paste0(exposure, levels[a$a + 1L], ifelse(a$l == 1L, "", paste0(":", en[a$l])))
  ix <- data.frame(role = c(rep("effect", nrow(a)), rep("nuisance", nrow(b))), cause = c(a$j, b$j),
                   term = c(if (S > 1L) paste0(tb, at[a$m]) else tb, if (M > 1L) paste0(zn[b$l], at[b$m]) else zn[b$l]),
                   level = c(levels[a$a + 1L], rep(NA_character_, nrow(b))), modifier = c(ifelse(a$l == 1L, NA_character_, en[a$l]), rep(NA_character_, nrow(b))),
                   time = c(if (S > 1L) times[a$m] else rep(if (M == 1L) times else NA_real_, nrow(a)), times[b$m]), effect = c(effect[a$j], rep(NA_character_, nrow(b))),
                   stringsAsFactors = FALSE)
  ix$name <- paste0(ifelse(ix$role == "effect", "", "nuisance "), ix$cause, ":", ix$term)
  ix
}

.joint_core <- function(time, status, level, J, L, times, constant, effect, E, Z, weights, group, cens_z, cluster, max_iter, tol, threads, infl = FALSE) {
  n <- length(time); M <- length(times); pe <- ncol(E); q <- ncol(Z)
  P <- (if (constant) 1L else M) * J * (L - 1L) * pe + M * J * q
  pc <- if (is.null(cens_z)) 0L else ncol(cens_z)
  cl <- if (is.null(cluster)) NULL else match(cluster, unique(cluster)) - 1L
  nc <- if (is.null(cl)) n else max(cl) + 1L
  r <- .C(SX_binjoint_fit, as.integer(n), as.integer(J), as.integer(L), as.integer(M), as.integer(constant), as.integer(unname(.joint_codes[effect])),
          as.double(time), as.integer(status), as.integer(level), as.double(times), as.integer(pe), .rm(E), as.integer(q), .rm(Z),
          as.integer(!is.null(weights)), if (is.null(weights)) double(1) else as.double(weights), as.integer(!is.null(group)),
          if (is.null(group)) integer(1) else as.integer(group), as.integer(pc), if (pc) .rm(cens_z) else double(1), as.integer(!is.null(cl)),
          if (is.null(cl)) integer(1) else as.integer(cl), as.integer(if (is.null(cl)) 0L else nc), as.integer(max_iter), as.double(tol), as.integer(threads),
          coef = double(P), var_robust = double(P * P), var_analytic = double(P * P), as.integer(infl), infl = double(if (infl) nc * P else 1L),
          cens_beta = double(max(pc, 1L)), cens_var = double(max(pc, 1L)^2), ipcw = double(M * n), n_events = integer(M * J), const = double(3L * (J + 1L)),
          info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  ev <- matrix(r$n_events, M, J, byrow = TRUE, dimnames = list(paste0("t=", times), seq_len(J)))
  if (r$rc == -3L) {
    w <- which(t(ev) == 0L, arr.ind = TRUE)[1L, ]
    stop("cifreg_binom: no event of cause ", w[[1L]], " up to time ", format(times[w[[2L]]]), call. = FALSE)
  }
  if (r$rc == -4L) stop("cifreg_binom: the Cox model of the censoring time did not converge", call. = FALSE)
  if (r$rc == -5L) stop("cifreg_binom: ", length(times), " times with ", P, " coefficients and ", n, " subjects need too much memory; give fewer times", call. = FALSE)
  .sx_rc(r$rc, "cifreg_binom")
  list(coef = r$coef, vcov_robust = matrix(r$var_robust, P, P), vcov_analytic = matrix(r$var_analytic, P, P), infl = if (infl) matrix(r$infl, nc, P, byrow = TRUE),
       iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], n_events = ev, const = matrix(r$const, J + 1L, 3L, byrow = TRUE),
       cens_coefficients = if (pc) stats::setNames(r$cens_beta, colnames(cens_z)),
       cens_vcov = if (pc) matrix(r$cens_var, pc, pc, dimnames = list(colnames(cens_z), colnames(cens_z))), ipcw = matrix(r$ipcw, n, M, dimnames = list(NULL, rownames(ev))))
}

# the level of the exposure, the design of the covariates and that of the modifiers for the rows of newdata
.joint_rows <- function(object, newdata) {
  if (!object@exposure %in% names(newdata)) stop("newdata does not have the variable(s) of the model: '", object@exposure, "'", call. = FALSE)
  x <- as.character(newdata[[object@exposure]])
  lv <- match(x, object@exposure_levels) - 1L
  if (any(is.na(lv) & !is.na(x)))
    stop("newdata: ", object@exposure, " has the value '", x[is.na(lv) & !is.na(x)][1L], "', a level that the model was not fitted to (levels: ",
         paste(object@exposure_levels, collapse = ", "), ")", call. = FALSE)
  Z <- .binreg_design(.sx_newX(object, newdata))
  if (nrow(Z) != length(lv)) Z <- Z[rep(1L, length(lv)), , drop = FALSE]                     # a formula without covariates
  E <- if (is.null(object@modifier_terms)) matrix(1, length(lv), 1L) else {
    v <- .sx_newdata_lacks(all.vars(object@modifier_terms), newdata, environment(object@modifier_terms), NULL)
    if (length(v)) stop("newdata does not have the variable(s) of the model: ", paste0("'", v, "'", collapse = ", "), call. = FALSE)
    .binreg_design(.sx_newX_terms(object@modifier_terms, newdata, object@modifier_xlevels, object@modifier_contrasts, attr(object@modifier_terms, "dataClasses"), "the model"))
  }
  list(level = lv, Z = Z, E = E)
}

S7::method(predict, BinRegJointFit) <- function(object, newdata = NULL, times = NULL, cause = 1L, se = FALSE, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "cifreg_binom()")
  if (is.null(cause)) cause <- 1L
  if (!is.numeric(cause) || length(cause) != 1L || !cause %in% seq_len(object@K)) stop("cause must be the number of one cause, between 1 and ", object@K, call. = FALSE)
  if (is.null(times)) times <- object@times
  at <- match(times, object@times)
  if (anyNA(at))
    stop("the model was fitted for the cumulative incidence at time", if (length(object@times) > 1L) "s", " ", paste(vapply(object@times, format, ""), collapse = ", "),
         " only (no risk at ", paste(vapply(times[is.na(at)], format, ""), collapse = ", "), "); fit it at the times you need", call. = FALSE)
  lv <- object@exposure_codes; Z <- object@X; E <- object@E
  if (!is.null(newdata)) {
    r <- .joint_rows(object, newdata)
    lv <- r$level; Z <- r$Z; E <- r$E
  }
  n <- length(lv); M <- length(object@times); J <- object@K
  use <- which(!is.na(lv) & rowSums(!is.finite(Z)) == 0 & rowSums(!is.finite(E)) == 0)           # NA for a row with a missing value, as the other models
  v <- if (isTRUE(se) && all(is.finite(object@vcov))) object@vcov
  dn <- list(NULL, paste0("t=", times))
  risk <- sd <- matrix(NA_real_, n, length(times), dimnames = dn)
  if (length(use)) {
    k <- length(use)
    r <- .C(SX_binjoint_predict, k, as.integer(J), length(object@exposure_levels), M, as.integer(object@constant), as.integer(unname(.joint_codes[object@effect])),
            as.integer(lv[use]), ncol(E), .rm(E[use, , drop = FALSE]), ncol(Z), .rm(Z[use, , drop = FALSE]), as.double(object@coefficients), as.integer(!is.null(v)),
            if (is.null(v)) double(1) else as.double(v), risk = double(k * M * J), se = double(if (is.null(v)) 1L else k * M * J), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    if (r$rc == -3L) stop("predict(): the risks of a row cannot be computed, because its covariates are too far from the data of the fit", call. = FALSE)
    .sx_rc(r$rc, "predict() of cifreg_binom()")
    pick <- function(x) aperm(array(x, c(J, M, k)), c(3L, 2L, 1L))[, at, as.integer(cause), drop = FALSE]
    risk[use, ] <- pick(r$risk)
    if (!is.null(v)) sd[use, ] <- pick(r$se)
  }
  if (!isTRUE(se)) return(risk)
  list(cif = risk, se = sd)
}

S7::method(estimates, BinRegJointFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  ix <- object@index
  scale <- ifelse(ix$role == "effect", paste0("log ", .joint_names[ix$effect], " of the cumulative incidence"), "polytomous log-odds product (nuisance)")
  .est_frame(ix$cause, ix$term, ix$role, scale, object@coefficients, .se_of(object), level, ix$role == "effect")
}

.joint_times <- function(x) paste0(if (length(x@times) > 1L) "times " else "time ", paste(vapply(x@times, format, ""), collapse = ", "))

.render_binjoint <- function(x, level, detail) {
  e <- estimates(x, level = level)
  M <- length(x@times); L <- length(x@exposure_levels)
  covs <- setdiff(colnames(x@X), "(Intercept)")
  w <- x@ipcw[x@ipcw > 0]
  count <- tabulate(x@exposure_codes + 1L, L)
  out <- c(paste0("Joint direct regression for the cumulative incidence of all causes at ", .joint_times(x)),
           paste0("  Subjects: ", x@n, "   events by cause up to ", if (M > 1L) "each time" else "this time", ": ",
                  paste(vapply(seq_len(x@K), function(j) paste0("cause ", j, ": ", paste(x@events[, j], collapse = ", ")), ""), collapse = "; ")),
           paste0("  Exposure: ", x@exposure, " (", paste0(x@exposure_levels, ": ", count, collapse = ", "), "), reference ", x@exposure_levels[1L]),
           paste0("  Adjusted for: ", if (length(covs)) paste(.pretty_terms(covs, x@xlevels), collapse = ", ") else "no covariates"),
           if (!is.null(x@modifiers)) paste0("  Effect modifiers: ", x@modifiers),
           if (M > 1L) (if (x@constant) "  Effects: constant over these times (baseline risks free at each time)" else "  Effects: separate for each time"),
           if (!is.null(x@weights)) "  Case weights: used in the estimating equation and in the censoring model",
           if (!is.null(x@cens_text)) paste0("  Censoring groups: ", x@cens_text, " (", length(x@cens_levels), " levels)"),
           if (!is.null(x@cens_z)) paste0("  Censoring model: Cox regression on ", x@cens_formula, " (Breslow baseline; coefficients ",
                                          paste(names(x@cens_coefficients), format(unname(x@cens_coefficients), digits = 3), sep = " = ", collapse = ", "), ")")
           else "  Censoring model: no covariates (Breslow estimate of the censoring distribution)",
           paste0("  Weights 1/G: median ", format(stats::median(w), digits = 3), ", maximum ", format(max(w), digits = 3)),
           paste0("  Standard errors: ", if (x@variance == "analytic") "analytic over " else "robust sandwich over ",
                  if (is.null(x@cluster)) "subjects" else "clusters",
                  if (x@variance == "analytic") " (infinitesimal jackknife; includes the estimated censoring model)" else ", censoring weights taken as known"))
  for (j in seq_len(x@K)) {
    ej <- e[e$role == "effect" & e$cause == j, , drop = FALSE]
    out <- c(out, "", paste0("Cause ", j, ": ", .joint_names[[x@effect[j]]], " (", x@effect[j], ") of the exposure"),
             .effect_lines(.joint_pretty(ej, x), x@effect[j], level))
  }
  k <- x@constancy
  if (!is.null(k))
    out <- c(out, "", "Wald tests that the effects are the same at all times",
             .table_lines(data.frame(cause = k$cause, `chi-square` = .num(k$statistic, 2L), df = k$df, p = .pval(k$p.value), check.names = FALSE)))
  if (detail) {
    nu <- e[e$role == "nuisance", , drop = FALSE]
    out <- c(out, "", "Coefficients of the adjustment (polytomous log-odds product): not effects on the risk of a cause",
             .table_lines(data.frame(cause = nu$cause, term = nu$term, estimate = .num(nu$estimate, 4L), se = .num(nu$se, 4L))),
             "", "The fitted risks of the causes add up to less than 1 for every subject.",
             if (!is.null(x@modifiers)) "With effect modifiers the first line of a level is its effect where all modifiers are 0 (or at their reference level); the others are factors on it.",
             if (M > 1L && x@constant) "To check that the effects are constant over the times fit constant = FALSE: its Wald tests compare the times.",
             "Absolute risks for a patient: predict(fit, newdata, cause = ).")
  }
  c(out, .status_lines(x@converged, x@flags),
    if (!x@converged) c("  With few subjects still at risk at the time the weighted equation may have no solution (the fitted risks of the causes run to a sum of 1):",
                        "  use an earlier time, fewer covariates or modifiers, or fewer levels of the exposure."))
}

# "trtB" becomes "trt: B vs A", also before a modifier or a time
.joint_pretty <- function(e, x) {
  for (l in x@exposure_levels[-1L]) {
    a <- paste0(x@exposure, l)
    hit <- startsWith(e$term, a) & substr(e$term, nchar(a) + 1L, nchar(a) + 1L) %in% c("", ":", " ")
    rest <- substring(e$term[hit], nchar(a) + 1L)
    e$term[hit] <- paste0(x@exposure, ": ", l, " vs ", x@exposure_levels[1L], sub("^:", ", times ", rest))
  }
  e
}

S7::method(logLik, BinRegJointFit) <- function(object, ...)
  stop("cifreg_binom() solves an estimating equation with estimated weights; it has no likelihood, so logLik(), AIC() and BIC() are not defined", call. = FALSE)

S7::method(residuals, BinRegJointFit) <- function(object, type = c("dfbeta", "dfbetas"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  type <- match.arg(type)
  r <- .joint_core(object@time, object@status, object@exposure_codes, object@K, length(object@exposure_levels), object@times, object@constant, object@effect, object@E,
                   object@X, object@weights, object@cens_group, object@cens_z, object@cluster, 50L, 1e-10, object@threads, infl = TRUE)
  D <- r$infl
  colnames(D) <- object@index$name
  if (type == "dfbetas") {
    se <- .sx_se(r$vcov_analytic)
    D <- matrix(.sx_ew("div", as.double(D), rep(se, each = nrow(D))), nrow(D), ncol(D), dimnames = dimnames(D))
  }
  if (!is.null(object@cluster)) rownames(D) <- as.character(unique(object@cluster))
  D
}

# the texts and values of the forest plot of the effects, common to base graphics and ggplot2
.joint_figure <- function(x, level) {
  e <- estimates(x, level = level)
  e <- .joint_pretty(e[e$role == "effect", , drop = FALSE], x)
  one <- length(unique(x@effect)) == 1L
  e$label <- paste0(if (x@K > 1L) paste0("Cause ", e$cause, ", "), e$term, if (!one) paste0(" (", x@effect[e$cause], ")"))
  nm <- .joint_names[[x@effect[1L]]]
  list(e = e, sub = paste0(toupper(substr(.joint_times(x), 1L, 1L)), substring(.joint_times(x), 2L), ": effects of ", x@exposure, " with ", format(100 * level), "% intervals"),
       xlab = if (one) paste0(toupper(substr(nm, 1L, 1L)), substring(nm, 2L), " of the cumulative incidence (log scale)") else "Ratio (measure in brackets, log scale)")
}

S7::method(plot, BinRegJointFit) <- function(x, level = 0.95, col = "#0072B2", lty = 1, lwd = 2, interval = TRUE, reference = TRUE,
                                             title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  .sx_warn_converged(list(x = x), environment())
  .sx_method_cause(list(...), x, "plot()")
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }
  g <- .joint_figure(x, level)
  lb <- .sx_text_set(list(title = NULL, sub = g$sub, xlab = g$xlab, ylab = NULL), title, subtitle, xlab, ylab, caption)
  .effects_base(g$e$label, g$e$exp_estimate, g$e$exp_lower, g$e$exp_upper, 1, TRUE, lb, col, lty, lwd, interval, reference, cex, list(...))
  invisible(x)
}
