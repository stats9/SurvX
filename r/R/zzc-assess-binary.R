# assess(outcome = ): predicted probabilities of a binary outcome, without times and without censoring.
#   The estimators are those of the uncensored outcome at one time: with every weight equal to 1 the Brier score, the grouped calibration table,
#   the net benefit and the ROC curve of the core are the ordinary ones (mean squared error, proportions, Vickers and Elkin 2006, empirical curve). Internally a
#   case is an event at time 1 and a control is a subject seen event-free until time 2 (as roc_curve(outcome = ) does for the predictive values). What differs
#   from the assessment of a time to an event is computed by routines for a binary outcome: the variance of the AUC (DeLong et al. 1988,
#   sc_roc_binary), and the smooth calibration curve, the calibration slope and calibration in the large (logistic models, sc_binary_calibration).

.binary_measures <- c("brier", "auc", "calibration", "slope", "decision", "roc", "threshold")

# 0/1 codes of a binary outcome and the names of its two values; the second level of a factor is the case
.sx_binary_outcome <- function(outcome, data) {
  name <- "outcome"
  if (is.character(outcome) && length(outcome) == 1L) {
    name <- outcome; outcome <- .sx_column(outcome, data, "outcome")
  }
  if (!is.atomic(outcome)) stop("outcome must be binary: 0/1, logical or a factor with two levels (the second level is the case)", call. = FALSE)
  if (anyNA(outcome)) stop("outcome has missing values", call. = FALSE)
  if (is.factor(outcome) && nlevels(outcome) == 2L) return(list(y = as.integer(outcome) - 1L, name = name, control = levels(outcome)[1L], case = levels(outcome)[2L]))
  if (!(is.logical(outcome) || is.numeric(outcome)) || !is.null(dim(outcome)) || !length(outcome) || !all(outcome %in% c(0, 1)))
    stop("outcome must be binary: 0/1, logical or a factor with two levels (the second level is the case)", call. = FALSE)
  list(y = as.integer(outcome), name = name, control = if (is.logical(outcome)) "FALSE" else "0", case = if (is.logical(outcome)) "TRUE" else "1")
}

# logistic calibration of one vector of probabilities (core: sc_binary_calibration)
.sx_binary_calibration <- function(y, risk, z = 0, wt = NULL, cl = NULL, grid = numeric(0)) {
  n <- length(y); ng <- length(grid)
  r <- .C("SX_binary_calibration", as.integer(n), as.integer(y), as.double(risk), as.double(z), as.integer(!is.null(wt)), if (is.null(wt)) double(1) else as.double(wt),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), observed = double(n), out = double(11L), as.integer(ng), if (ng) as.double(grid) else double(1),
          grid_obs = double(max(ng, 1L)), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc < 0L) .sx_rc(r$rc, "calibration")
  out <- r$out; out[is.nan(out)] <- NA_real_
  on_grid <- r$grid_obs[seq_len(ng)]; on_grid[is.nan(on_grid)] <- NA_real_
  list(fitted = r$rc == 0L, observed = r$observed, grid = on_grid, ici = out[1:3], slope = out[4:7], large = out[8:11])
}

# .sx_assess() for a binary outcome: the same array, with the measures of the smooth calibration curve from the logistic model
# fits: the logistic calibration of every source when it is already there
.binary_assess <- function(y, risks, groups, level, mask = 7L, wt = NULL, cl = NULL, fits = NULL) {
  smooth <- bitwAnd(mask, 4L) > 0L && bitwAnd(mask, 8L) == 0L
  A <- .sx_assess(ifelse(y == 1L, 1, 2), y, risks, 1, 1L, groups, level, NULL, if (smooth) mask + 8L else mask, wt, cl)
  if (smooth) for (k in seq_along(risks)) if (!anyNA(risks[[k]])) A$a[c("ici", "e50", "e90"), 1L, k] <-
    (if (is.null(fits)) .sx_binary_calibration(y, risks[[k]], 0, wt, cl) else fits[[k]])$ici
  A
}

# the areas with their covariance matrix (DeLong et al. 1988) and every paired difference
.binary_auc <- function(y, risks, labs, wt, cl, level) {
  r <- .roc_binary_core(y, unlist(lapply(risks, as.double), use.names = FALSE), length(risks), wt, cl)
  .sx_rc(r$rc, "AUC")
  a <- r$auc; a[is.nan(a)] <- NA_real_
  .roc_auc_table(a, r$cov, labs, NA_real_, level)
}
# difference, se and p of source m minus source r, from the paired comparisons
.binary_auc_pair <- function(compare, labs, m, r) {
  i <- which(compare$source1 == labs[min(m, r)] & compare$source2 == labs[max(m, r)])
  c(if (m < r) compare$diff[i] else .sx_ew("neg", compare$diff[i]), compare$se[i], compare$p[i])
}

# every pair of sources, as .sx_pair_diffs(): the reference of a pair is the source with the lower Brier score
.binary_pair_diffs <- function(labs, y, risks, measures, wt, cl, level) {
  use <- intersect(c("brier", "auc"), measures)
  if (length(risks) < 2L || !length(use)) return(NULL)
  pairs <- utils::combn(length(risks), 2L)
  cmp <- if ("auc" %in% use) .binary_auc(y, risks, labs, wt, cl, level)$compare
  rows <- list()
  for (k in seq_len(ncol(pairs))) {
    two <- pairs[, k]
    A <- .binary_assess(y, risks[two], 2L, level, 1L, wt, cl); ref <- A$ref[1L]
    if (is.na(ref)) next
    m <- two[-ref]; r <- two[ref]
    for (b in use) {
      v <- if (b == "brier") A$a[c("brier_diff", "brier_diff_se", "brier_diff_p"), 1L, -ref] else .binary_auc_pair(cmp, labs, m, r)
      rows[[length(rows) + 1L]] <- data.frame(measure = b, model = labs[m], reference = labs[r], difference = v[[1L]], se = v[[2L]], p = v[[3L]])
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out$p_holm <- NA_real_
  for (g in unique(out$measure)) out$p_holm[out$measure == g] <- .sx_p_holm(out$p[out$measure == g])
  out <- out[order(match(out$measure, use)), ]
  row.names(out) <- NULL
  out
}

# calibration() for a binary outcome: the risk groups of the core, the smooth curve of the logistic model
.binary_calibration_table <- function(y, risk, groups, level, wt, cl, band, seed, sm) {
  n <- length(y); tm <- ifelse(y == 1L, 1, 2)
  r <- .C("SX_calibration", as.integer(n), as.double(tm), as.integer(y), 1L, as.double(risk), 1, as.integer(groups), pred = double(groups), obs = double(groups), size = double(groups),
          error = double(1), m = integer(1), as.integer(!is.null(wt)), if (is.null(wt)) double(1) else as.double(wt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "calibration")
  k <- seq_len(r$m); a <- .binary_assess(y, list(risk), groups, level, 12L, wt, cl)$a[, 1L, 1L]
  o <- order(risk)
  bd <- if (band > 0L && sm$fitted) .calibration_band(tm, y, risk, 1, 1L, wt, cl, band, seed, level,
                                                      function(time, status, risk, t, cause, cw, grid) .sx_binary_calibration(status, risk, 0, cw, NULL, grid)$grid)
  structure(data.frame(group = k, n = r$size[k], predicted = r$pred[k], observed = r$obs[k]), error = r$error, oe = unname(a[c("oe", "oe_lower", "oe_upper")]),
            ici = sm$ici[1L], e50 = sm$ici[2L], e90 = sm$ici[3L], smooth = if (sm$fitted) data.frame(predicted = as.double(risk)[o], observed = sm$observed[o]), band = bd)
}

# the sources as a named list: numeric vectors of probabilities, risk_input() objects of one time, or fitted models
.binary_inputs <- function(x) {
  is_risk <- function(i) S7::S7_inherits(i, SurvXRisk)
  if (is.matrix(x) && is.numeric(x)) x <- stats::setNames(lapply(seq_len(ncol(x)), function(j) x[, j]), colnames(x))
  else if (is.data.frame(x)) x <- as.list(x)
  else if (!identical(class(x), "list")) x <- list(x)
  if (!length(x)) stop("x must hold predicted probabilities, a risk_input() object or a fitted model, or a list of them", call. = FALSE)
  for (i in seq_along(x)) {
    v <- x[[i]]
    if (is.numeric(v) && is.matrix(v) && ncol(v) == 1L) x[[i]] <- v <- as.double(v)
    if (is.null(v) || is.character(v) || is.logical(v) || is.factor(v) || is.data.frame(v) || identical(class(v), "list") || (is.numeric(v) && !is.null(dim(v))))
      stop("element ", i, " of x is neither a vector of predicted probabilities, a risk_input() object nor a fitted model (it is of class '", class(v)[1L], "')", call. = FALSE)
    if (is_risk(v) && length(v@times) != 1L)
      stop("element ", i, " of x holds the risks at ", length(v@times), " times, but a binary outcome has no time: give the probabilities of one of them, or time and status in place of outcome", call. = FALSE)
    if (S7::S7_inherits(v) && !is_risk(v)) .assess_refuse(v, i)
  }
  nm <- names(x); if (is.null(nm)) nm <- rep("", length(x))
  plain <- vapply(x, function(v) is.numeric(v) || is_risk(v), logical(1)); many <- length(x) > 1L
  for (i in which(is.na(nm) | nm == "")) nm[i] <- if (is_risk(x[[i]]) && x[[i]]@label != "risk") x[[i]]@label else paste0(if (plain[i]) "risk" else class(x[[i]])[1L], if (many) paste0(" ", i))
  if (anyDuplicated(nm)) stop("the sources need different names (name the list)", call. = FALSE)
  names(x) <- nm
  x
}

# predicted probability of the case for the rows of d
.binary_risk <- function(inp, d, n, lab, pf, oc) {
  if (is.numeric(inp) || S7::S7_inherits(inp, SurvXRisk)) {
    r <- if (is.numeric(inp)) as.double(inp) else as.double(inp@risk[, 1L])
    if (length(r) != n) stop(lab, ": ", length(r), " predicted probabilities but ", n, " subjects in the outcome", call. = FALSE)
  } else {
    if (is.null(d)) stop(lab, ": give data to predict for (data = )", call. = FALSE)
    r <- if (!is.null(pf)) tryCatch(.assess_call(pf, inp, d, NULL, 1L), error = function(e) stop(lab, ": the function given in predict = failed: ", conditionMessage(e), call. = FALSE))
         else if (S7::S7_inherits(inp)) stop(lab, ": a model of class '", sub("^SurvX::", "", class(inp)[1L]), "' predicts the risk of an event by a time, but a binary outcome has no time: ",
                                             "give time and status in place of outcome, or predict = function(object, newdata) with the probability of the case", call. = FALSE)
         else tryCatch(.binary_model_risk(inp, d, oc), error = function(e)
           stop(lab, ": assess() could not get predicted probabilities from a model of class '", class(inp)[1L], "': ", sub("[.]$", "", conditionMessage(e)),
                ". Give the probabilities themselves (a numeric vector), or predict = function(object, newdata) { ... } that returns them", call. = FALSE))
  }
  if (is.numeric(r) && length(r) == n && all(is.finite(r))) {
    lim <- c(.sx_reduce("min", as.double(r)), .sx_reduce("max", as.double(r)))
    if (lim[1L] < 0 || lim[2L] > 1) stop(lab, ": the predictions are not probabilities (range ", format(lim[1L]), " to ", format(lim[2L]), "); give the probability of the case", call. = FALSE)
  }
  .assess_check(r, n, 1, lab)
}

# probability of the case from a model of another package. A matrix with one column for each class is read by the name of the case, else its second column
.binary_model_risk <- function(fit, d, oc) {
  of_case <- function(p) {
    if (is.data.frame(p)) p <- as.matrix(p)
    if (!is.matrix(p)) return(p)
    if (ncol(p) != 2L) stop("it gives the probabilities of ", ncol(p), " classes, not of two", call. = FALSE)
    p[, if (oc$case %in% colnames(p)) oc$case else 2L]
  }
  reg <- .assess_registered(fit)
  if (!is.null(reg)) return(.assess_call(reg$predict, fit, d, NULL, 1L))
  # rms::lrm() objects have the class "glm" too, without its family
  if (inherits(fit, "lrm")) return(as.double(stats::predict(fit, newdata = d, type = "fitted")))
  if (inherits(fit, "glm")) {
    if (!isTRUE(stats::family(fit)$family %in% c("binomial", "quasibinomial"))) stop("its family is ", stats::family(fit)$family, ", not binomial", call. = FALSE)
    return(as.double(stats::predict(fit, newdata = d, type = "response")))
  }
  if (inherits(fit, "rpart") && identical(fit$method, "class")) return(of_case(stats::predict(fit, newdata = d, type = "prob")))
  if (inherits(fit, "randomForest") && identical(fit$type, "classification")) return(of_case(stats::predict(fit, newdata = d, type = "prob")))
  if (inherits(fit, "ranger")) {
    if (!identical(fit$treetype, "Probability estimation")) stop("it is a ranger forest of type '", fit$treetype, "'; fit it with probability = TRUE", call. = FALSE)
    return(of_case(stats::predict(fit, data = d)$predictions))
  }
  if (inherits(fit, "train")) return(of_case(stats::predict(fit, newdata = d, type = "prob")))
  if (inherits(fit, c("coxph", "survreg", "flexsurvreg", "rfsrc", "FGR", "CauseSpecificCox")))
    stop("it predicts the time to an event or its risk by a time, but a binary outcome has no time; give time and status in place of outcome", call. = FALSE)
  if (requireNamespace("riskRegression", quietly = TRUE)) for (k in class(fit)) {
    f <- utils::getS3method("predictRisk", k, optional = TRUE, envir = asNamespace("riskRegression"))
    if (is.function(f) && !"times" %in% all.names(body(f))) return(of_case(f(fit, newdata = d)))
  }
  stop("no rule is known for it", call. = FALSE)
}

.binary_reversed <- function(lab, auc, upper, case) {
  if (!isTRUE(.sx_cmp("lt", upper, .sx_below_half))) return(NULL)
  paste0(lab, ": the AUC is ", .num(auc, 3L), ", with its whole interval below 0.5: the cases have LOWER predicted probabilities than the others. ",
         "Check that the predictions are the probability of the case (outcome = ", case, ") and not of the other value")
}

# the arguments that belong to a time to an event: refused when they are given and differ from their defaults
.binary_no_time <- function(given) {
  bad <- names(given)[given]
  if (length(bad)) stop("assess(): with outcome = (a binary outcome) there is no time and no censoring, so ", paste(bad, collapse = ", "), if (length(bad) > 1L) " have" else " has",
                        " no meaning; leave ", if (length(bad) > 1L) "them" else "it", " out, or give time and status in place of outcome", call. = FALSE)
}

.assess_binary <- function(cl, x, outcome, data, measures, groups, level, thresholds, predict, fit, validation, folds, B, seed, rng, cluster, weights, calibration_band, by, cutoffs) {
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  groups <- as.integer(groups)
  if (length(groups) != 1L || is.na(groups) || groups < 2L) stop("groups must be a whole number >= 2", call. = FALSE)
  if (calibration_band != 0 && calibration_band < 20) stop("calibration_band must be 0 (no band) or a whole number >= 20, the number of bootstrap replicates", call. = FALSE)
  if (!is.character(measures)) .sx_check_measures(measures, .binary_measures)
  auto <- identical(measures, "auto")
  if (auto) chosen <- setdiff(.binary_measures, "threshold")
  else {
    why <- c(ibs = "the integrated Brier score averages over several times", cindex = "the concordance index of a binary outcome is its AUC: use measures = \"auc\"",
             d = "D and R2_D are defined for a time to an event")
    no <- intersect(as.character(measures), names(why))
    if (length(no)) stop("measures = \"", no[1L], "\" has no meaning for a binary outcome: ", why[[no[1L]]], call. = FALSE)
    chosen <- .sx_check_measures(measures, .binary_measures)
  }
  inputs <- .binary_inputs(x); labs <- names(inputs); M <- length(inputs)
  pf <- .assess_named(predict, labs, "predict", is.function)
  fits <- .assess_fit_list(fit, labs)
  if (validation == "none" && !is.null(fits)) stop("fit = is used only with validation = \"cv\" or \"bootstrap\"", call. = FALSE)
  if (validation != "none" && is.null(fits))
    stop("validation = \"", validation, "\" needs fit = function(data), which fits the model to a training set and returns a model (or a list of such functions named like the sources)", call. = FALSE)
  val_m <- if (validation != "none") intersect(chosen, c("brier", "auc", "calibration", "slope", "threshold"))
  if (validation != "none" && is.null(data)) stop("validation by refitting needs data (data = ): the training sets are rows of it", call. = FALSE)
  if (validation != "none" && !length(val_m))
    stop("validation = \"", validation, "\" refits for the Brier score (with IPA), the AUC, calibration (O/E, ICI), the calibration slope and the values at cutoffs; measures = ",
         paste0("\"", chosen, "\"", collapse = ", "), " asks none of them: add one, or leave validation out", call. = FALSE)
  cutoffs <- .assess_cutoffs(cutoffs, "threshold" %in% chosen, B)
  by <- .sx_check_by(by, chosen, "assess()")
  oc <- .sx_binary_outcome(outcome, data); y <- oc$y; n <- length(y)
  if (!is.null(data) && nrow(data) != n) stop("outcome has ", n, " values but data has ", nrow(data), " rows", call. = FALSE)
  if (n < 2L) stop("outcome must have one value per subject", call. = FALSE)
  des <- .assess_design(weights, cluster, data, n, "assess"); wt <- des$w; clc <- des$cl
  used <- if (is.null(wt)) rep(TRUE, n) else .sx_cmp("gt", wt, 0)
  if (!any(y[used] == 1L) || !any(y[used] == 0L)) stop("the outcome needs at least one case and one control", call. = FALSE)
  risks <- lapply(seq_len(M), function(k) .binary_risk(inputs[[k]], data, n, labs[k], pf[[labs[k]]], oc)); names(risks) <- labs
  notes <- character(0)
  for (k in seq_len(M)) {
    if (.sx_reduce("min", risks[[k]]) == .sx_reduce("max", risks[[k]]))
      notes <- c(notes, paste0(labs[k], ": every subject has the same predicted probability, so the model does not discriminate (AUC 0.5) and has no smooth calibration curve and no slope"))
    edge <- sum(risks[[k]] == 0 | risks[[k]] == 1)
    if (edge && any(c("calibration", "slope") %in% chosen))
      notes <- c(notes, paste0(labs[k], ": ", edge, " predicted probabilit", if (edge > 1L) "ies are" else "y is", " exactly 0 or 1, whose logit is infinite; ",
                               "the smooth calibration curve and the slope take 1e-10 and 1 - 1e-10, and the slope depends strongly on such values"))
  }
  cases <- sum(y[used]); few <- min(cases, sum(used) - cases)
  if (few < 5) notes <- c(notes, paste0("only ", few, " subject", if (few != 1) "s", " in the smaller of the two groups: the estimates are unstable"))
  gr <- as.integer(.sx_ew("pmin", groups, .sx_ew("idiv", sum(used), 20)))
  if (gr < groups) { gr <- max(gr, 2L); if (gr < groups && "calibration" %in% chosen) notes <- c(notes, paste0("groups reduced from ", groups, " to ", gr, " (at least 20 subjects per calibration group)")); groups <- gr }
  notes <- c(notes, .binary_design_notes(des))
  if (any(c("brier", "auc") %in% chosen))
    notes <- c(notes, paste0(c(if ("brier" %in% chosen) "standard error of the Brier score: that of a mean of squared differences",
                               if ("auc" %in% chosen) "standard errors and tests of the AUC: DeLong et al. (1988)"), collapse = "; "))
  tm <- ifelse(y == 1L, 1, 2)
  # the lowest Brier score names the reference, also when only the AUC is asked for
  mask <- 1L * ("brier" %in% chosen || (M > 1L && "auc" %in% chosen)) + 2L * ("auc" %in% chosen) + 4L * ("calibration" %in% chosen)
  smooth <- if (any(c("calibration", "slope") %in% chosen)) lapply(risks, function(r) .sx_binary_calibration(y, r, .sx_qnorm(.sx_upper_prob(level)), wt, clc))
  A <- if (mask > 0L) .binary_assess(y, risks, groups, level, mask, wt, clc, smooth)
  tab <- .assess_build_table(labs, 1, A, chosen, M)
  if ("auc" %in% chosen) {
    a <- .binary_auc(y, risks, labs, wt, clc, level)
    tab$auc <- a$table$auc; tab$auc_se <- a$table$se; tab$auc_lower <- a$table$lower; tab$auc_upper <- a$table$upper
    for (k in seq_len(M)) { z <- .binary_reversed(labs[k], tab$auc[k], tab$auc_upper[k], oc$case); if (!is.null(z)) { notes <- c(notes, z); warning("assess(): ", z, call. = FALSE) } }
  }
  if (M > 1L && !is.null(A) && length(by)) {
    ref <- if (by == "auc") which.max(tab$auc) else A$ref[1L]
    if (by == "auc" && "brier" %in% chosen) tab <- .sx_rebase(tab, ref, "", tm, y, 1, 1L, risks, NULL, wt, clc)
    if ("auc" %in% chosen && length(ref) && !is.na(ref)) for (m in seq_len(M))
      tab[m, c("auc_diff", "auc_diff_se", "auc_diff_p")] <- if (m == ref) c(0, NA_real_, NA_real_) else .binary_auc_pair(a$compare, labs, m, ref)
    tab$reference <- if (length(ref)) labs[ref] else NA_character_
  }
  if (is.null(seed) && (calibration_band > 0L || validation != "none" || !is.null(cutoffs))) seed <- .sx_seed_used <- .resolve_seed(NULL, rng, need = TRUE)
  else if (calibration_band > 0L || validation != "none" || !is.null(cutoffs)) .sx_seed_used <- .resolve_seed(seed, rng, need = TRUE)
  cal <- slope <- dec <- roc <- thr <- val <- NULL
  if ("calibration" %in% chosen) {
    band_seed <- if (calibration_band > 0L) .resolve_seed(seed, rng, need = TRUE)
    if (calibration_band > 0L) notes <- c(notes, paste0("calibration band: pointwise ", format(100 * level), "% percentile bootstrap interval of the smooth calibration curve (", calibration_band,
                                                        " replicates, resampling ", if (is.null(clc)) "subjects" else "whole clusters", "; Efron and Tibshirani 1993)"))
    cal <- stats::setNames(lapply(seq_len(M), function(k) list(.binary_calibration_table(y, risks[[k]][, 1L], groups, level, wt, clc, calibration_band, band_seed, smooth[[k]]))), labs)
    if (anyNA(tab$ici)) notes <- c(notes, "smooth calibration curve (ICI, E50, E90): missing where the 10th, 50th and 90th percentiles of the predictions are not distinct or fewer than 3 cases or controls are there")
    notes <- c(notes, "smooth calibration curve: a logistic model of the outcome with a restricted cubic spline (3 knots) of the logit of the predicted probability (Austin et al. 2020, sec. 2)")
  }
  if ("slope" %in% chosen) {
    s <- vapply(smooth, function(b) c(b$slope, b$large), numeric(8L))
    slope <- .df(list(source = labs, slope = s[1L, ], se = s[2L, ], lower = s[3L, ], upper = s[4L, ], in_the_large = s[5L, ], in_the_large_se = s[6L, ], in_the_large_lower = s[7L, ], in_the_large_upper = s[8L, ]))
    if (anyNA(slope$slope)) notes <- c(notes, "calibration slope: missing where the predictions are constant or separate the cases from the controls completely (the estimate is infinite)")
    notes <- c(notes, "calibration slope: the coefficient of the logit of the predicted probability in a logistic model of the outcome; calibration in the large: the intercept when that slope is fixed at 1 (Steyerberg et al. 2004)")
    for (v in c("slope", "se", "lower", "upper")) tab[[if (v == "slope") v else paste0("slope_", v)]] <- slope[[v]]
  }
  if ("decision" %in% chosen) {
    dec <- decision_curve(lapply(risks, function(r) r[, 1L]), tm, y, t = 1, cause = 1L, thresholds = thresholds, weights = wt)
    dec$t <- NA_real_
  }
  if ("roc" %in% chosen) { roc <- lapply(risks, function(r) .sx_roc(tm, y, r[, 1L], 1, 1L, NULL, wt)); attr(roc, "time") <- NA_real_ }
  if (validation != "none") {
    vx <- list(inputs = inputs, sf = list(), ctx = list(cutoffs = cutoffs, z = .sx_qnorm(.sx_upper_prob(level)), level = level, binary = TRUE))
    val <- .assess_validate(fits, labs, risks, data, tm, y, 1, 1L, pf, validation, folds, B, .resolve_seed(seed, rng, need = TRUE), groups, level, cluster, wt, clc, val_m, vx, binary = oc)
    val$table$time <- NULL; val$threshold$time <- NULL
    notes <- c(notes, val$notes)
  }
  if ("threshold" %in% chosen) {
    thr <- .assess_threshold(risks, labs, 1, tm, y, 1L, cutoffs, NULL, wt, clc, level, B, .resolve_seed(seed, rng, need = TRUE))$table
    thr$time <- NULL
    notes <- c(notes, paste0("sensitivity, specificity, PPV and NPV at the cutoffs: proportions, a subject being positive when the predicted probability is at least the cutoff; the predictive values hold for the ",
                             "prevalence of the sample; intervals: ", format(100 * level), "% percentile bootstrap (", B, " replicates, resampling ", if (is.null(clc)) "subjects" else "whole clusters", "; Efron and Tibshirani 1993)"))
  }
  tab$time <- NULL
  RiskAssessment(model_call = cl, settings = .sx_settings(), outcome = list(name = oc$name, case = oc$case, control = oc$control), table = tab, calibration = cal, decision = dec, concordance = NULL,
                 measures = chosen, skipped = data.frame(measure = character(0), reason = character(0), stringsAsFactors = FALSE), notes = unique(notes), labels = labs, times = NA_real_, cause = 1L,
                 n = as.integer(n), events = as.double(cases), level = level, groups = groups, censoring = NULL, landmark = NULL, integrated = NULL, by = by,
                 pairs_data = if (M > 1L) list(status = y, wt = wt, cl = clc), cindex_info = NULL, roc = roc, slope = slope, dstat = NULL, threshold = thr, risks = risks, validation = val)
}

.binary_design_notes <- function(des) {
  out <- character(0)
  if (!is.null(des$w)) {
    s <- .sx_reduce("sum", des$w)
    out <- paste0("case weights: every measure is the one of the data set in which subject i is repeated weight i times (exact for whole-number weights); the standard errors treat the weights as part of each subject's ",
                  "data (an extension of the cited estimators); the effective sample size is ", format(.sx_ew("round_digits", .sx_ew("div", .sx_ew("mul", s, s), .sx_reduce("sum", .sx_ew("mul", des$w, des$w))), 1)), " of ", length(des$w), " subjects")
  }
  if (!is.null(des$cl)) out <- c(out, .assess_design_notes(list(w = NULL, cl = des$cl)))
  out
}
