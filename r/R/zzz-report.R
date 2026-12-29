# report() of assess(), compare_models() and model_guide(): one self-contained HTML file with the printed summary, the figures, the tables, the
# methods in words, the settings, the call and the references. Layout only: every number is one of the result (project rule 1).

# The name of the file to write. Without a name the report goes to the temporary directory of the session and nowhere else: a package does not write to
# the working directory or the home directory unasked (CRAN Repository Policy).
.rp_file <- function(file, width = 7, height = 5) {
  own <- is.null(file)
  if (own) file <- tempfile("SurvX-report-", fileext = ".html")
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) stop("file must be the name of one file", call. = FALSE)
  if (!dir.exists(dirname(file))) stop("file: the folder ", dirname(file), " does not exist", call. = FALSE)
  if (dir.exists(file)) stop("file: ", file, " is a folder", call. = FALSE)
  for (a in c("width", "height")) {
    v <- get(a)
    if (!is.numeric(v) || !isTRUE(v > 0 && v <= 200)) stop(a, " must be a positive number of inches, 200 or smaller", call. = FALSE)
  }
  if (own) structure(file, temporary = TRUE) else file
}

# After the file has been written: its name is told, and a temporary report is shown, in an interactive session only
.rp_done <- function(file) {
  own <- isTRUE(attr(file, "temporary")); file <- as.vector(file)
  message("report written to ", normalizePath(file, mustWork = FALSE),
          if (own) "\nThis file is temporary and is deleted when R ends; give file = \"report.html\" to keep a report.")
  if (own && interactive()) {
    show <- getOption("viewer")
    tryCatch(if (is.function(show)) show(file) else utils::browseURL(file), error = function(e) NULL)
  }
  invisible(file)
}

# one figure as a picture inside the file; a figure that this result does not have is named with the reason
.rp_image <- function(draw, name, width, height) {
  tf <- tempfile(fileext = ".png"); on.exit(unlink(tf))
  grDevices::png(tf, width = width, height = height, units = "in", res = 110)
  why <- tryCatch({ draw(); NULL }, error = function(e) conditionMessage(e), finally = grDevices::dev.off())
  if (!is.null(why)) return(paste0("<p>Figure not drawn (", .html_text(name), "): ", .html_text(why), "</p>"))
  paste0("<img alt='", .html_text(name), "' src='data:image/png;base64,", .b64(readBin(tf, "raw", file.info(tf)$size)), "'/>")
}

# the names of the columns in words, part by part: brier_diff_p_cv is "Brier difference p (cross-validated)"
.rp_words <- c(brier = "Brier", null = "null model", ipa = "IPA", auc = "AUC", oe = "O/E", ici = "ICI", e50 = "E50", e90 = "E90", calib = "calibration", diff = "difference",
               ibs = "IBS", se = "SE", npar = "parameters", aic = "AIC", bic = "BIC", loglik = "log-likelihood", holm = "(Holm)", concordance = "C index",
               d = "D", r2 = "R2_D", ppv = "PPV", npv = "NPV", lr = "LR", chisq = "chi-square", conv = "converged", net = "net", cv = "(cross-validated)", validated = "(validated)")
.rp_name <- function(v) vapply(strsplit(sub("r2_d", "r2", sub("^d_aic$", "dAIC", v), fixed = TRUE), "_", fixed = TRUE), function(p) paste(ifelse(p %in% names(.rp_words), .rp_words[p], p), collapse = " "), "")
.rp_counts <- c("n", "npar", "df", "pairs", "group", "cause", "cond", "folds_failed", "folds_not_converged")

.rp_cell <- function(v, name) {
  if (is.logical(v)) return(ifelse(is.na(v), "-", ifelse(v, "yes", "no")))
  if (is.factor(v)) v <- as.character(v)
  if (is.character(v)) return(ifelse(is.na(v) | !nzchar(v), "-", if (name == "measure") .rp_name(v) else v))
  if (name %in% .rp_counts) return(.num(v, 0L))
  if (name %in% c("time", "cutoff", "threshold", "tau")) return(ifelse(is.na(v), "-", trimws(format(v, trim = TRUE))))
  if (grepl("(^|_)p(_|$)", name)) return(.pval(v))
  .num(v, if (grepl("^(brier|ibs|difference|se$)", name)) 4L else if (grepl("^(aic|bic|d_aic|loglik|chisq|statistic)", name)) 2L else 3L)
}

# a data frame as an HTML table: limits as one column "95% CI" behind their estimate in place of the standard error, texts to the left, numbers to the right
.rp_table <- function(d, level = 0.95, drop = character()) {
  d <- d[, setdiff(names(d), drop), drop = FALSE]
  low <- grep("(^|_)lower(_cv)?$", names(d), value = TRUE); high <- sub("lower", "upper", low, fixed = TRUE); low <- low[high %in% names(d)]
  gone <- c(sub("lower", "upper", low, fixed = TRUE), sub("lower", "se", low, fixed = TRUE))
  of <- sub("_lower", "", low, fixed = TRUE); own <- of != low & of %in% names(d)           # brier_lower_cv belongs to brier_cv
  order <- unlist(lapply(setdiff(names(d), c(gone, low[own])), function(k) c(k, low[own & of == k])))
  head <- character(); cells <- list(); left <- logical()
  for (k in order) {
    if (k %in% low) {
      digits <- if (grepl("^brier", k) || "ibs" %in% names(d)) 4L else 3L
      v <- .ci_text(d[[k]], d[[sub("lower", "upper", k, fixed = TRUE)]], digits); v[is.na(d[[k]])] <- "-"
      head <- c(head, trimws(.rp_name(sub("lower", paste0(.pct(level), " CI"), k, fixed = TRUE))))
    } else { v <- .rp_cell(d[[k]], k); head <- c(head, .rp_name(k)) }
    left <- c(left, is.character(d[[k]]) || is.factor(d[[k]])); cells[[length(cells) + 1L]] <- v
  }
  side <- ifelse(left, " class='t'", "")
  row <- function(v, tag) paste0("<tr>", paste0("<", tag, side, ">", .html_text(v), "</", tag, ">", collapse = ""), "</tr>")
  paste0("<table>", row(head, "th"), paste(vapply(seq_len(nrow(d)), function(i) row(vapply(cells, `[[`, "", i), "td"), ""), collapse = ""), "</table>")
}

# the blocks of a result that exist, each with its title
.rp_tables <- function(x, blocks, level = 0.95, drop = list()) {
  out <- character()
  for (k in names(blocks)) {
    d <- tryCatch(as.data.frame(x, what = k), error = function(e) NULL)
    if (!is.null(d) && nrow(d)) out <- c(out, paste0("<h3>", .html_text(blocks[[k]]), "</h3>"), .rp_table(d, level, drop[[k]]))
  }
  out
}

.rp_list <- function(v) if (length(v) < 2L) v else paste(paste(v[-length(v)], collapse = ", "), "and", v[length(v)])

# the page: title, printed summary, figures, tables, methods, settings, call, references
.rp_page <- function(x, title, summary, figures, tables, methods, keys) {
  used <- as.data.frame(methods_used(x)); used[[2L]][is.na(used[[2L]])] <- "-"; names(used) <- c("setting", "value")
  c("<!DOCTYPE html>", paste0("<html lang='en'><head><meta charset='utf-8'><title>SurvX: ", .html_text(title), "</title>"),
    "<style>body{font-family:system-ui,sans-serif;max-width:1150px;margin:2em auto;padding:0 1em;color:#222;line-height:1.5}",
    "table{border-collapse:collapse;font-size:13px;margin:1em 0;display:block;overflow-x:auto}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right;vertical-align:top}td{white-space:nowrap}",
    "th.t,td.t{text-align:left;white-space:normal}pre{background:#f6f6f6;padding:1em;white-space:pre-wrap;font-size:12px}img{max-width:100%}</style></head><body>",
    paste0("<h1>", .html_text(title), "</h1>"), paste0("<p>SurvX ", as.character(utils::packageVersion("SurvX")), ", ", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>"),
    "<h2>Summary</h2>", paste0("<pre>", paste(.html_text(summary), collapse = "\n"), "</pre>"),
    "<h2>Figures</h2>", figures, if (length(tables)) c("<h2>Tables</h2>", tables),
    "<h2>Methods</h2>", paste0("<p>", .html_text(methods), "</p>"),
    "<h2>Settings</h2>", .rp_table(used), "<h2>Code</h2>", paste0("<pre>", paste(.html_text(deparse(x@model_call, width.cutoff = 100L)), collapse = "\n"), "</pre>"),
    "<h2>References</h2>", paste0("<p>", .html_text(.scan_refs(unique(keys))), "</p>"), "</body></html>")
}

.rp_write <- function(page, file) {
  writeLines(enc2utf8(page), file, useBytes = TRUE)
  .rp_done(file)
}

# the measures of time to an event in words, shared by assess() and compare_models()
.rp_measures <- function(m, groups = 10L) c(
  if ("brier" %in% m) "The Brier score is the mean squared difference between the outcome and the predicted risk, weighted by the inverse probability of censoring (Graf et al. 1999; Gerds and Schumacher 2006); the index of prediction accuracy (IPA) is 1 minus its ratio to the score of a prediction without covariates (Kattan and Gerds 2018).",
  if ("ibs" %in% m) "The integrated Brier score (IBS) is the average of the Brier score over the range of the times.",
  if ("auc" %in% m) "The time-dependent AUC is the probability that a subject with the event by the time has a higher predicted risk than a subject without it (Blanche et al. 2013).",
  if ("roc" %in% m) "The ROC curve uses the same definition of cases and controls and the same weights.",
  if ("calibration" %in% m) paste0("Calibration compares predicted and observed risk: observed over expected (O/E), ", groups, " groups by predicted risk (Gerds et al. 2014), and the mean (ICI), median (E50) and 90th percentile (E90) of the absolute difference from a smooth calibration curve (Austin et al. 2020)."),
  if ("slope" %in% m) "The calibration slope is the coefficient of the complementary log-log of the predicted risk in a Cox model for the event (the model of the smooth calibration curve; Austin et al. 2020).",
  if ("d" %in% m) "D and R2_D are the measures of prognostic separation and explained variation of Royston and Sauerbrei (Collett 2015, Section 3.12.1).",
  if ("threshold" %in% m) "Sensitivity, specificity and the predictive values classify a subject as positive when the predicted risk reaches the cutoff (Heagerty et al. 2000).",
  if ("decision" %in% m) "The decision curve gives the net benefit of treating the subjects whose predicted risk reaches a threshold, against treating all and treating none (Vickers and Elkin 2006; Vickers et al. 2008).")
.rp_keys <- function(m) c("graf1999", "gerds2006", if ("brier" %in% m) "kattan2018", if (any(c("auc", "roc") %in% m)) "blanche2013", if ("calibration" %in% m) "gerds2014",
                          if (any(c("calibration", "slope") %in% m)) "austin2020", if ("d" %in% m) "collett2015", if ("threshold" %in% m) "heagerty2000", if ("decision" %in% m) c("vickers2006", "vickers2008"))
.rp_holm <- "The p-values of the differences between all pairs are adjusted within a measure and time by the method of Holm (1979)."

.rp_assess_methods <- function(x) {
  m <- x@measures; several <- length(x@labels) > 1L; pairs <- several && any(c("brier", "auc", "ibs") %in% m)
  if (!is.null(x@outcome)) return(list(c(
    paste0("The predicted probabilities of a binary outcome (", x@outcome$name, ", event: ", x@outcome$case, ") were evaluated in ", x@n, " subjects."),
    if ("brier" %in% m) "The Brier score is the mean squared difference between the outcome and the predicted probability; the index of prediction accuracy (IPA) is 1 minus its ratio to the score of a prediction without covariates (Kattan and Gerds 2018).",
    if ("auc" %in% m) "The AUC is the probability that a subject with the event has a higher predicted probability than a subject without it; its variance and the tests are those of DeLong et al. (1988).",
    if ("calibration" %in% m) paste0("Calibration compares predicted and observed probability: observed over expected (O/E), ", x@groups, " groups by predicted probability, and the mean (ICI), median (E50) and 90th percentile (E90) of the absolute difference from a smooth curve of a logistic model (Austin et al. 2020; Agresti 2013)."),
    if ("slope" %in% m) "The calibration slope and the calibration in the large come from logistic models of the outcome on the logit of the predicted probability (Steyerberg et al. 2004).",
    if ("threshold" %in% m) "Sensitivity, specificity and the predictive values classify a subject as positive when the predicted probability reaches the cutoff.",
    if ("decision" %in% m) "The decision curve gives the net benefit of treating the subjects whose predicted probability reaches a threshold, against treating all and treating none (Vickers and Elkin 2006).",
    if (pairs) sub(" and time", "", .rp_holm, fixed = TRUE), if (!is.null(x@validation)) paste0("Validation: ", x@validation$info, "."),
    paste0("Intervals have level ", .pct(x@level), ".")), c(.method_keys(x), if ("brier" %in% m) "kattan2018", if (pairs) "holm1979")))
  ci <- x@cindex_info
  list(c(paste0("The predicted risk of cause ", x@cause, " by the time", if (length(x@times) > 1L) "s ", if (length(x@times) == 1L) " ", .rp_list(format(x@times, trim = TRUE)), " was evaluated in ", x@n, " subjects",
                if (!is.null(x@landmark)) paste0(" still at risk at the landmark time ", format(x@landmark)), "."),
         .rp_measures(m, x@groups),
         if ("cindex" %in% m && !is.null(ci)) paste0("The concordance index is that of ", if (ci$method == "uno") "Uno et al. (2011), weighted by the inverse probability of censoring" else "Harrell et al. (1982)",
                                                     "; it ranks over the whole follow-up and is no measure of the risk at one time (Blanche et al. 2019)."),
         paste0("Censoring weights: ", x@censoring$label, "."), if (pairs) .rp_holm, if (!is.null(x@validation)) paste0("Validation: ", x@validation$info, "."),
         paste0("Intervals have level ", .pct(x@level), ".")),
       c(.method_keys(x), .rp_keys(m), if ("cindex" %in% m) c(if (identical(ci$method, "uno")) "uno2011" else "harrell1982", "blanche2019"), if (pairs) "holm1979",
         if (!is.null(x@validation)) c("hastie2009", if (x@validation$method == "bootstrap") c("efron1983", "harrell1996"))))
}

S7::method(report, RiskAssessment) <- function(x, file = NULL, width = 7, height = 5, ...) {
  .sx_check_args(); file <- .rp_file(file, width, height)
  m <- x@measures; figures <- character()
  show <- function(what, name, ...) { more <- list(...); figures <<- c(figures, .rp_image(function() do.call(plot, c(list(x, what = what), more)), name, width, height)) }
  if (!is.null(x@calibration)) { if (is.null(x@outcome)) for (u in x@times) show("calibration", paste("calibration at time", format(u)), time = u) else show("calibration", "calibration") }
  for (k in c("brier", "auc", "roc", "decision")) if (if (k %in% c("roc", "decision")) !is.null(S7::prop(x, k)) else k %in% m) show(k, c(brier = "Brier score", auc = "AUC", roc = "ROC curve", decision = "decision curve")[[k]])
  show("risk", "distribution of the predicted risks")
  how <- .rp_assess_methods(x); diffs <- grep("_diff|^reference$", names(x@table), value = TRUE)
  blocks <- c(table = "Measures", integrated = "Integrated Brier score", concordance = "Concordance index", if (!is.null(x@outcome)) c(slope = "Calibration slope and calibration in the large"),
              d = "D and R2_D", threshold = "Values at the cutoffs", differences = "Differences between the sources", validation = "Validation", validation_threshold = "Validated values at the cutoffs")
  if (ncol(x@table) <= if (is.null(x@outcome)) 2L else 1L) blocks <- blocks[names(blocks) != "table"]
  .rp_write(.rp_page(x, "Assessment of predicted risks", .assess_lines(x, TRUE), figures,
                     .rp_tables(x, blocks, x@level, list(table = c(diffs, if (!is.null(x@outcome)) grep("^slope", names(x@table), value = TRUE)), integrated = c("diff", "diff_se", "diff_p"))), how[[1L]], how[[2L]]), file)
}

S7::method(report, ModelComparison) <- function(x, file = NULL, width = 8, height = 4.5, ...) {
  .sx_check_args(); file <- .rp_file(file, width, height)
  m <- x@measures; cv <- x@folds >= 2L; tab <- x@table
  has <- c(ipa = "brier", auc = "auc", calib_error = "calibration", ibs = "ibs"); has <- names(has)[has %in% m]
  figures <- vapply(has, function(k) .rp_image(function() plot(x, measure = k), c(ipa = "IPA", auc = "AUC", calib_error = "calibration error", ibs = "integrated Brier score")[[k]], width, height), "")
  if (!length(figures)) figures <- "<p>The measures of this comparison are tables; no figure is drawn.</p>"
  diffs <- grep("_diff|^reference", names(tab), value = TRUE); crossed <- setdiff(grep("_cv$", names(tab), value = TRUE), diffs); apparent <- setdiff(names(tab), c("model", "time", crossed, diffs))
  plain <- function(d) stats::setNames(d, sub("_cv$", "", names(d)))
  tables <- c(if (length(crossed)) c("<h3>Cross-validated measures</h3>", .rp_table(plain(tab[, setdiff(names(tab), c(apparent, diffs)), drop = FALSE]))),
              if (length(apparent)) c("<h3>Apparent measures (the data of the fit)</h3>", .rp_table(tab, drop = c(crossed, diffs))),
              .rp_tables(x, c(integrated = "Integrated Brier score", threshold = "Values at the cutoffs", differences = "Differences between the models", lr = "Likelihood-ratio tests of nested models", fit = "Fits to the full data"),
                         drop = list(integrated = grep("diff|^reference", names(x@integrated), value = TRUE))))
  pairs <- nrow(x@fit) > 1L && any(c("brier", "auc", "ibs") %in% m)
  methods <- c(paste0("The models were compared by the predicted risk of cause ", x@cause, " by the time", if (length(unique(tab$time)) > 1L) "s ", if (length(unique(tab$time)) == 1L) " ", .rp_list(format(unique(tab$time), trim = TRUE)),
                      if (!is.null(x@landmark)) paste0(", in the ", x@landmark$n, " subjects still at risk at the landmark time ", format(x@landmark$s)), "."),
               if (cv) paste0("Every model was fitted to the full data and refitted in ", x@folds, "-fold cross-validation; the cross-validated measures use the predictions for the subjects left out, pooled over the folds (Hastie et al. 2009, Section 7.10). Apparent measures use the data of the fit and are too favourable.")
               else "Every model was fitted once; the measures are apparent (the data of the fit) and too favourable for a model with many parameters: cross-validation (folds = 5) corrects this.",
               .rp_measures(m), if (pairs) .rp_holm, "Censoring weights: Kaplan-Meier estimate of the censoring distribution.")
  .rp_write(.rp_page(x, "Comparison of prediction models", utils::capture.output(print(x)), figures, tables, methods, c(.rp_keys(m), if (cv) "hastie2009", if (pairs) "holm1979")), file)
}

S7::method(report, SurvXModelGuide) <- function(x, file = NULL, width = 7, height = 5, ...) {
  .sx_check_args(); file <- .rp_file(file, width, height)
  y <- tryCatch(all.names(x@call_formula[[2L]])[1L], error = function(e) ""); late <- .mgp_late_entry(x@call_formula)
  what <- if (identical(y, "Interval")) character() else if (x@K > 1L) c("incidence", if (length(attr(stats::terms(x@call_formula, data = x@call_data), "term.labels"))) "ratios")
          else if (late) "hazard" else c(if (length(x@fits)) "survival", "hazard", "loglog")
  names_of <- c(survival = "survival", hazard = "hazard", loglog = "log cumulative hazard", incidence = "cumulative incidence", ratios = "hazard ratios")
  figures <- c(vapply(what, function(k) .rp_image(function() plot(x, what = k), names_of[[k]], width, height), ""),
               if (!is.null(x@comparison)) .rp_image(function() plot(x@comparison), "cross-validated comparison", width, height),
               if (!is.null(x@scan)) .rp_image(function() plot(x@scan, which = "ranking"), "ranking of the scan", width, height))
  if (!length(figures)) figures <- "<p>The figures of a guide need exact or right-censored times; turnbull() draws the curve of interval-censored times.</p>"
  tables <- .rp_tables(x, c(models = "Functions of the package for this question", route = "Kind of model", families = "Parametric families", nested = "Likelihood-ratio tests of nested families",
                            directcif = "Parametric cumulative incidence", checks = "Tests of proportional hazards"), drop = list(checks = if (x@K == 1L) "cause"))
  if (!is.null(x@scan)) tables <- c(tables, "<h3>Scan of candidate models (model_scan())</h3>", paste0("<pre>", paste(.html_text(.scan_lines(x@scan)), collapse = "\n"), "</pre>"))
  methods <- c("The question (the aim and, with competing events, the estimand) was stated by the user and was not read from the data. The kind of model follows from published rules: Latimer (2011) and Rutherford et al. (2020) for extrapolation and the choice of a parametric family, Austin et al. (2016), Austin and Fine (2017) and Latouche et al. (2013) for competing events.",
               if (!is.null(x@checks)) paste0("Proportional hazards were tested for every covariate of the models that answer the question; the p-values are adjusted by the method of Holm (1979) and compared with ", format(x@alpha), "."),
               if (!is.null(x@families) || !is.null(x@direct)) "Parametric models were fitted by maximum likelihood and compared by the AIC; models within 2 of the smallest have substantial support (Burnham and Anderson 2004). The fit to the observed data does not show that an extrapolation is plausible.",
               if (!is.null(x@comparison) || !is.null(x@scan)) "Predictions were compared by cross-validation.",
               "The guide gives reasons and does not decide. Inference after the choice of a model on the same data has none of the guarantees of a model chosen in advance (Berk et al. 2013).")
  .rp_write(.rp_page(x, "Model guide", .mg_lines(x, detail = TRUE), figures, tables, methods, .method_keys(x)), file)
}
