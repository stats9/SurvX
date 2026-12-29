# Validation of the measures of assess() by refitting: K-fold cross-validation and the optimism-corrected bootstrap.
# The user gives fit = function(data) that fits the model to a training set and returns a source that assess() accepts (a model of this
# package or of another package, handled with predict = as for the full data). Only layout lives here: the measures themselves come from
# the core (.sx_assess).

# fit = : NULL, one function for every source, or a list of functions named like the sources
.assess_fit_list <- function(fit, labs) {
  if (is.null(fit)) return(NULL)
  if (is.function(fit)) return(stats::setNames(rep(list(fit), length(labs)), labs))
  if (is.list(fit) && !is.data.frame(fit) && length(fit) && !is.null(names(fit)) && all(nzchar(names(fit))) && all(vapply(fit, is.function, logical(1)))) {
    bad <- setdiff(names(fit), labs)
    if (length(bad)) stop("fit = has the names ", paste(bad, collapse = ", "), " which are not sources of x (", paste(labs, collapse = ", "), ")", call. = FALSE)
    out <- stats::setNames(vector("list", length(labs)), labs); out[names(fit)] <- fit; return(out)
  }
  stop("fit must be a function(data) that fits the model to a training set, or a list of such functions named like the sources", call. = FALSE)
}

# the rows of the units that are resampled or kept together: one row per subject, or the rows of each cluster
.assess_units <- function(cluster, d, n) {
  if (is.null(cluster)) return(as.list(seq_len(n)))
  cv <- if (is.character(cluster) && length(cluster) == 1L) { if (is.null(d) || !cluster %in% names(d)) stop("cluster = '", cluster, "' is not a column of data", call. = FALSE); d[[cluster]] } else cluster
  if (length(cv) != n || anyNA(cv)) stop("cluster must give one value per subject (", n, "), without missing values", call. = FALSE)
  unname(split(seq_len(n), factor(cv, levels = unique(cv))))
}

.assess_validate <- function(fits, labs, risks, d, time, status, times, cause, pf, method, folds, B, seed, groups, level, cluster, cwt = NULL, clc = NULL, which = c("brier", "auc", "calibration"), extra = NULL, binary = NULL) {
  n <- length(time); nt <- length(times); M <- length(labs)
  units <- .assess_units(cluster, d, n); nu <- length(units)
  # binary: the outcome of assess(outcome = ), whose predictions have no time and whose calibration curve is a logistic model
  risk_of <- function(model, nd, k) if (is.null(binary)) .assess_risk(model, nd, times, cause, nrow(nd), labs[k], pf[[labs[k]]]) else .binary_risk(model, nd, nrow(nd), labs[k], pf[[labs[k]]], binary)
  measured <- function(tm, st, r, mask, w, cl) (if (is.null(binary)) .sx_assess(tm, st, list(r), times, cause, groups, level, NULL, mask, w, cl) else .binary_assess(st, list(r), groups, level, mask, w, cl))$a[, , 1L, drop = FALSE]
  rows <- list(); notes <- character(0); thr_rows <- list()
  xw <- if (!is.null(extra)) intersect(which, .assess_extra_names) else character(0)
  cal <- "calibration" %in% which
  if (method == "cv") {
    if (!is.numeric(folds) || length(folds) != 1L || folds < 2 || folds != round(folds)) stop("folds must be a whole number >= 2", call. = FALSE)
    if (nu < folds) stop("fewer ", if (is.null(cluster)) "subjects" else "clusters", " (", nu, ") than folds (", folds, ")", call. = FALSE)
    ufold <- .sx_folds(if (is.null(cluster)) status else rep(0L, nu), as.integer(folds), seed)   # the folds of compare_models()
    fold <- integer(n); for (u in seq_len(nu)) fold[units[[u]]] <- ufold[u]
  } else {
    if (!is.numeric(B) || length(B) != 1L || B < 10 || B != round(B)) stop("B must be a whole number >= 10", call. = FALSE)
    draws <- .sx_resample(nu, as.integer(B), seed)
  }
  for (k in seq_len(M)) {
    fk <- fits[[labs[k]]]
    if (is.null(fk)) { notes <- c(notes, paste0(labs[k], ": no fit function was given for this source, it is not validated")); next }
    app <- measured(time, status, risks[[k]], 7L, cwt, clc)
    nfail <- 0L
    # the statistics of the extra block: the apparent values, with the score of the model for D and the concordance index
    xk <- xw
    if (length(xk) && any(c("d", "cindex") %in% xk) && is.numeric(extra$sf[[labs[k]]])) {
      notes <- c(notes, paste0(labs[k], ": a score given as numbers cannot be recomputed for the refitted models, D and the concordance index are not validated for it"))
      xk <- setdiff(xk, c("d", "cindex"))
    }
    score_of <- function(model, nd, fallback) {
      s <- tryCatch(.assess_score(model, extra$sf[[labs[k]]], nd, cause, nrow(nd))$score, error = function(e) NULL)
      if (is.null(s)) as.double(fallback[, 1L]) else s
    }
    sapp <- if (any(c("d", "cindex") %in% xk)) score_of(extra$inputs[[k]], d, risks[[k]]) else NULL
    xapp <- if (length(xk)) .vstats(xk, time, status, risks[[k]], times, cause, cwt, clc, sapp, extra$ctx) else list()
    if (method == "cv") {
      pooled <- matrix(NA_real_, n, nt); pscore <- rep(NA_real_, n)
      for (f in seq_len(folds)) {
        te <- which(fold == f)
        r <- tryCatch({ m <- fk(d[-te, , drop = FALSE]); nd <- d[te, , drop = FALSE]; rr_ <- risk_of(m, nd, k)
                        if (any(c("d", "cindex") %in% xk)) pscore[te] <- score_of(m, nd, rr_); rr_ }, error = function(e) e)
        if (inherits(r, "error")) { nfail <- nfail + 1L; notes <- c(notes, paste0(labs[k], ", fold ", f, ": ", conditionMessage(r))) }
        else pooled[te, ] <- r
      }
      if (nfail) { notes <- c(notes, paste0(labs[k], ": ", nfail, " of ", folds, " folds failed, the cross-validated measures are missing")); val <- NULL }
      else val <- measured(time, status, pooled, 7L, cwt, clc)
      get <- function(a, nm) if (is.null(a)) rep(NA_real_, nt) else a[nm, , 1L]
      cols <- list(source = rep(labs[k], nt), time = times)
      for (nm in c(if ("brier" %in% which) c("brier", "ipa"), if ("auc" %in% which) "auc", if (cal) c("oe", "ici"))) {
        cols[[nm]] <- get(app, nm); cols[[paste0(nm, "_validated")]] <- get(val, nm)
      }
      if (length(xk)) {
        xval <- if (nfail) lapply(xapp, function(v) rep(NA_real_, length(v))) else .vstats(xk, time, status, pooled, times, cause, cwt, clc, if (any(c("d", "cindex") %in% xk)) pscore, extra$ctx)
        cols <- .vcols(cols, xapp, xval, nt)
        if ("threshold" %in% xk) thr_rows[[length(thr_rows) + 1L]] <- .vthreshold(labs[k], times, extra$ctx$cutoffs, xapp$th, xval$th)
      }
      rows[[k]] <- .df(cols)
    } else {
      nr <- 3L + 2L * cal
      opt <- array(NA_real_, c(nr, nt, B))             # optimism of the Brier score, the IPA, the AUC (and O/E, ICI) in every replicate
      xlen <- if (length(xapp)) sum(lengths(xapp)) else 0L
      optx <- matrix(NA_real_, xlen, B)                # optimism of the statistics of the extra block
      for (b in seq_len(B)) {
        rr <- unlist(units[draws[b, ]], use.names = FALSE)
        res <- tryCatch({
          m <- fk(d[rr, , drop = FALSE])
          rb <- risk_of(m, d[rr, , drop = FALSE], k); ro <- risk_of(m, d, k)
          mk <- if (cal) 7L else 3L
          ab <- measured(time[rr], status[rr], rb, mk, cwt[rr], NULL)
          ao <- measured(time, status, ro, mk, cwt, NULL)
          if (length(xk)) {
            sb <- if (any(c("d", "cindex") %in% xk)) score_of(m, d[rr, , drop = FALSE], rb)
            so <- if (any(c("d", "cindex") %in% xk)) score_of(m, d, ro)
            xb <- .vstats(xk, time[rr], status[rr], rb, times, cause, cwt[rr], NULL, sb, extra$ctx)
            xo <- .vstats(xk, time, status, ro, times, cause, cwt, NULL, so, extra$ctx)
            optx[, b] <- .sx_ew("sub", unlist(xb, use.names = FALSE), unlist(xo, use.names = FALSE))
          }
          nmv <- c("brier", "ipa", "auc", if (cal) c("oe", "ici"))
          do.call(rbind, lapply(nmv, function(v) .sx_ew("sub", ab[v, , 1L], ao[v, , 1L])))
        }, error = function(e) NULL)
        if (is.null(res)) nfail <- nfail + 1L else opt[, , b] <- res
      }
      # every number is corrected by the mean of the replicates in which it is defined (a predictive value is not when nobody is on its
      # side of the cutoff); with fewer than half of them it is missing
      if (nfail) notes <- c(notes, paste0(labs[k], ": ", nfail, " of ", B, " bootstrap replicates failed and were left out"))
      gain <- function(v) { v <- v[!is.na(v)]; if (2L * length(v) < B) NA_real_ else .sx_reduce("mean", v) }
      mo <- apply(opt, c(1L, 2L), gain); mox <- if (xlen) apply(optx, 1L, gain) else numeric(0)
      few <- c(rowSums(!is.na(matrix(opt, nr * nt))), rowSums(!is.na(optx)))
      if (any(2L * few < B)) notes <- c(notes, paste0(labs[k], ": corrected values are missing where fewer than half of the ", B, " bootstrap replicates gave a value (the fewest: ", min(few), ")"))
      cols <- list(source = rep(labs[k], nt), time = times)
      if ("brier" %in% which) {
        cols$brier <- app["brier", , 1L]; cols$brier_validated <- .sx_ew("sub", app["brier", , 1L], mo[1L, ])
        cols$ipa <- app["ipa", , 1L]; cols$ipa_validated <- .sx_ew("sub", app["ipa", , 1L], mo[2L, ])
      }
      if ("auc" %in% which) { cols$auc <- app["auc", , 1L]; cols$auc_validated <- .sx_ew("sub", app["auc", , 1L], mo[3L, ]) }
      if ("brier" %in% which) cols$optimism_brier <- mo[1L, ]
      if ("auc" %in% which) cols$optimism_auc <- mo[3L, ]
      if (cal) { cols$oe <- app["oe", , 1L]; cols$oe_validated <- .sx_ew("sub", app["oe", , 1L], mo[4L, ]); cols$ici <- app["ici", , 1L]; cols$ici_validated <- .sx_ew("sub", app["ici", , 1L], mo[5L, ]) }
      if (length(xk)) {
        xval <- .vsplit(.sx_ew("sub", unlist(xapp, use.names = FALSE), mox), xapp)
        cols <- .vcols(cols, xapp, xval, nt)
        if ("threshold" %in% xk) thr_rows[[length(thr_rows) + 1L]] <- .vthreshold(labs[k], times, extra$ctx$cutoffs, xapp$th, xval$th)
      }
      rows[[k]] <- .df(cols)
    }
  }
  # a source whose score was given as numbers has no validated D and concordance index: its values are missing beside those of the others
  every <- unique(unlist(lapply(rows, names)))
  rows <- lapply(Filter(Negate(is.null), rows), function(r) { r[setdiff(every, names(r))] <- NA_real_; r[every] })
  tab <- do.call(rbind, rows)
  info <- if (method == "cv") paste0(folds, "-fold cross-validation: the model is refitted on the other folds, the risks of every subject come from the fold that left it out, ",
                                     "and the pooled out-of-fold risks are scored with the same measures (Hastie et al. 2009, sec. 7.10)")
          else paste0("optimism-corrected bootstrap, ", B, " replicates: the model is refitted in each bootstrap sample and scored there and on the original data; ",
                      "the average difference (the optimism) is subtracted from the apparent value (Efron 1983; Harrell et al. 1996)")
  notes <- c(notes, if (method == "bootstrap" && is.null(binary)) "bootstrap validation: no published study validates the optimism correction for the censoring-weighted Brier score and AUC, with or without competing risks (Gerds and Schumacher 2007 treat the Brier score without competing risks with a different bootstrap estimator); it is offered as the standard correction applied to these measures, and the censoring weights are re-estimated (Kaplan-Meier) in every sample",
             "the intervals of the apparent table do not apply to the validated values; the validation refits the model, which is the part the user function fit = defines")
  if (!is.null(cluster)) notes <- c(notes, "whole clusters are kept together in the folds and resampled in the bootstrap")
  if (length(xw) && is.null(binary)) notes <- c(notes, paste0("validated ", paste(xw, collapse = ", "), ": the same estimators as the apparent values, scored on the pooled out-of-fold risks or corrected for the bootstrap optimism; ",
                                           "D and the concordance index use the linear predictor of the refitted model (the risk at the first time when it has none); the correction of a rank-based index is offered without a published study of it for censored data"))
  list(table = tab, method = method, info = info, notes = notes, threshold = if (length(thr_rows)) do.call(rbind, thr_rows))
}

# ---- validation without fit =: refit from the stored call ----------------------------------------------------------------------
# A function(data) that evaluates the stored call of a model again on a training set. It is used only when, on the evaluation data,
# it gives back the predictions of the model itself; otherwise the validation stops and asks for fit =. Arguments with one value per
# row (weights, groups given as vectors) cannot follow the training sets and are refused.
.assess_refit <- function(model, name, risk, data, times, cause, predict_fun, env) {
  why <- function(text) stop("validation: ", name, " cannot be refitted from its stored call (", text, "); give fit = function(data), ",
                             "which fits the model to a training set and returns it", call. = FALSE)
  k <- model@model_call
  if (is.name(k[[1L]]) && exists(as.character(k[[1L]]), envir = asNamespace("SurvX"), mode = "function", inherits = FALSE))
    k[[1L]] <- get(as.character(k[[1L]]), envir = asNamespace("SurvX"))
  fun <- tryCatch(eval(k[[1L]], env), error = function(e) why(conditionMessage(e)))
  k[[1L]] <- fun
  k <- match.call(fun, k)
  per_row <- function(v) (is.atomic(v) || is.factor(v) || is.data.frame(v)) && NROW(v) == nrow(data) && NROW(v) > 1L
  for (a in setdiff(names(k)[-1L], c("formula", "data"))) {
    v <- tryCatch(eval(k[[a]], env), error = function(e) why(conditionMessage(e)))
    if (per_row(v)) why(paste0("the argument ", a, " = has one value for every row"))
  }
  fo <- tryCatch(eval(k$formula, env), error = function(e) why(conditionMessage(e)))
  if (inherits(fo, "formula")) for (v in setdiff(all.vars(fo), c(names(data), "."))) {
    z <- get0(v, envir = environment(fo) %||% env)
    if (!is.null(z) && per_row(z)) why(paste0("the variable ", v, " of the formula is not a column of data"))
  }
  again <- function(data) {
    e <- new.env(parent = env)
    assign(".sx_train", data, envir = e)
    kk <- k
    kk$data <- quote(.sx_train)
    eval(kk, e)
  }
  full <- tryCatch(suppressWarnings(again(data)), error = function(e) why(conditionMessage(e)))
  r <- tryCatch(.assess_risk(full, data, times, cause, nrow(data), name, predict_fun), error = function(e) why(conditionMessage(e)))
  gap <- .sx_reduce("maxabs", .sx_ew("sub", as.double(r), as.double(risk)))
  if (!is.finite(gap) || .sx_cmp("gt", gap, 1e-8))
    why("fitted again on data it does not give back the predictions of the model: the data differ from those of the fit, or the fit cannot be repeated, for example a random method without a seed")
  again
}

# one refitting function per source that is a fitted model; NULL for risks given as numbers
.assess_refit_list <- function(inputs, labs, risks, data, times, cause, pf, env) {
  out <- lapply(seq_along(inputs), function(i) {
    m <- inputs[[i]]
    if (S7::S7_inherits(m, SurvXRisk) || !is.call(tryCatch(m@model_call, error = function(e) NULL))) return(NULL)
    .assess_refit(m, labs[i], risks[[i]], data, times, cause, pf[[labs[i]]], env)
  })
  stats::setNames(out, labs)
}
