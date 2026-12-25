# compare_models(), compare_models() and model_scan() with strata(), cluster() and offset() in the formula (plan R4 consumers,
# option A, 2026-12-01): models that can use them are compared, models that cannot are reported with the reason and left
# out, never fitted without them. The joint and weighted directcif() models take strata, clusters and offsets (ADR-027,
# ADR-028).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

cmx_data <- function(n = 200, seed = 61) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), o = rnorm(n, 0, 0.3), cl = sample(1:50, n, TRUE))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, 0.1 * exp(-0.4 * d$z)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d
}

test_that("compare_models() with strata, cluster and offset equals compare_models() of the same models", {
  d <- cmx_data()
  fm <- Event(time, status) ~ x + z + strata(g) + offset(o)
  # every model that does not take offset() gives one warning: all are collected, and each must say why
  ws <- character(0)
  cm <- withCallingHandlers(compare_models(fm, d, times = c(2, 4), folds = 3, seed = 7, rng = "core"),
                            warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  # (a cause-specific Cox fold may also say that incidences were limited to 1: very few subjects at risk)
  expect_true(all(grepl("could not be fitted|were limited to 1", ws)))
  expect_true(all(c("Fine-Gray", "cause-specific Cox") %in% cm@table$model))
  cv <- compare_models(fm, d, models = list("Fine-Gray" = function(f, d) fg(f, d), "cause-specific Cox" = function(f, d) csc(f, d)),
                   times = c(2, 4), folds = 3, seed = 7, rng = "core")
  a <- cm@table[cm@table$model %in% c("Fine-Gray", "cause-specific Cox"), ]; b <- cv@table
  a <- a[order(a$model), ]; b <- b[order(b$model), ]
  # the measures of each model (not the differences to the reference model, which depend on the set of models)
  nums <- intersect(names(a)[vapply(a, is.numeric, logical(1))], names(b))
  nums <- nums[!grepl("_diff", nums)]
  expect_true(length(nums) > 0)
  for (nm in nums) expect_equal(a[[nm]], b[[nm]], tolerance = 1e-12)
  # the joint and weighted direct models are fitted with the strata and the offset (ADR-027, ADR-028), as directcif() in
  # compare_models()
  meas <- c("brier", "brier_cv", "ipa", "ipa_cv", "auc", "auc_cv")
  for (e in c("joint", "weighted")) {
    nmd <- paste0("direct gompertz PH", if (e == "weighted") ", weighted")
    dm <- cm@table[cm@table$model == nmd, ]
    expect_equal(nrow(dm), 2L)
    expect_true(all(is.finite(unlist(dm[meas]))))
    cvd <- compare_models(fm, d, models = stats::setNames(list(function(f, d) directcif(f, d, baseline = "gompertz", link = "PH", estimation = e)), nmd),
                      times = c(2, 4), folds = 3, seed = 7, rng = "core")
    for (nm in meas) expect_equal(dm[[nm]], cvd@table[[nm]], tolerance = 1e-12)
  }
  # the constrained model does not take strata or offsets: in the table with missing measures, never fitted without them
  expect_true(all(is.na(unlist(cm@table[grepl("constrained", cm@table$model), meas]))))
})

test_that("compare_models() and model_scan() accept strata, cluster and offset", {
  d <- cmx_data(seed = 62)
  fm <- Event(time, status) ~ x + z + strata(g) + cluster(cl) + offset(o)
  cv <- compare_models(fm, d, models = list(fg = function(f, d) fg(f, d)), times = 3, folds = 3, seed = 3, rng = "core")
  expect_true(is.finite(cv@table$brier[1L]))
  ms <- suppressWarnings(model_scan(Event(time, status) ~ x + z + strata(g) + offset(o), d, times = 3, folds = 3, seed = 3, rng = "core", depth = "quick"))
  tb <- ms@table
  expect_true(any(tb$fitted & grepl("Fine-Gray|cause-specific Cox", tb$model)))
  bad <- tb[!tb$fitted, ]
  expect_true(all(grepl("could not be fitted: ", bad$checks)))        # the reason is given
  # the offset matters: the same scan without it gives another Fine-Gray score
  m0 <- suppressWarnings(model_scan(Event(time, status) ~ x + z + strata(g), d, times = 3, folds = 3, seed = 3, rng = "core", depth = "quick"))
  expect_false(isTRUE(all.equal(tb$ibs_cv[tb$model == "Fine-Gray"], m0@table$ibs_cv[m0@table$model == "Fine-Gray"])))
})

test_that("models with the same predictions are shown as the same, without a p-value", {
  d <- cmx_data(seed = 71); d$ev <- as.integer(d$status == 1)
  cm <- compare_models(Event(time, ev) ~ x + z, d, times = c(1, 3), folds = 3, seed = 1, rng = "core",
                       models = list(Cox = sx_model("cox"), FG = sx_model("fg"), again = function(f, d) cox(f, d)))
  t <- cm@table
  for (k in c("brier_diff", "brier_diff_cv", "auc_diff", "auc_diff_cv")) expect_true(all(t[[k]] == 0))
  expect_true(all(is.na(t$brier_diff_p_cv)) && identical(unique(t$reference_cv), "Cox"))
  out <- capture.output(print(cm))
  expect_equal(sum(lengths(regmatches(out, gregexpr("the same", out)))), 6L)
  expect_equal(order(match(sub("^ +(\\S+) .*", "\\1", grep("^  (Cox|FG|again) ", out, value = TRUE)[1:3]), c("Cox", "FG", "again"))), 1:3)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(cm)); expect_silent(plot(cm, "auc", caption = NULL, highlight = FALSE))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_match(ggplot2::autoplot(cm, "auc")$labels$caption, "Orange diamond: the best model at each time; bars: 95% confidence intervals.", fixed = TRUE)
    expect_null(ggplot2::autoplot(cm, "auc", caption = NULL)$labels$caption)
  }
})

test_that("compare_models() and model_scan() refuse or flag values without a meaning", {
  d <- cmx_data(seed = 72)
  f <- Event(time, status) ~ x + z; m <- list(sx_model("fg"))
  cm <- function(..., models = m, times = 2, folds = 2) compare_models(f, d, models = models, times = times, folds = folds, seed = 1, rng = "core", ...)
  ms <- function(...) model_scan(f, d, folds = 2, seed = 1, rng = "core", depth = "quick", families = "fg", ...)
  expect_error(cm(folds = 5000), "fewer subjects")
  expect_error(cm(cause = 1.5), "cause")
  expect_error(cm(groups = 1), "groups")
  expect_error(cm(models = list("fg")), "models")
  expect_warning(cm(times = c(2, 1e4)), "UNRELIABLE VALUES at time")
  expect_error(ms(horizon = 1e-9), "nobody has the event")
  expect_error(ms(horizon = c(1, 2)), "horizon")
  expect_warning(ms(horizon = 1e4), "beyond the last observed time")
  s <- ms(models = list("a <b> & c" = sx_model("csc")))
  expect_error(plot(s, "fit", top = 0), "top")
  expect_error(report(s, file.path(tempdir(), "no", "x.html")), "does not exist")
  h <- tempfile(fileext = ".html"); on.exit(unlink(h)); suppressMessages(report(s, h))
  expect_true(any(grepl("a &lt;b&gt; &amp; c", readLines(h), fixed = TRUE)) && !any(grepl("a <b>", readLines(h), fixed = TRUE)))
})

test_that("the models with the clusters ignored keep an offset", {
  d <- cmx_data(seed = 73); d$ev <- as.integer(d$status == 1)
  s <- suppressWarnings(model_scan(Event(time, ev) ~ x + offset(o) + frailty(cl), d, folds = 2, seed = 1, rng = "core", depth = "quick"))
  expect_equal(coef(s@fits[["Cox, clusters ignored"]]), coef(cox(Event(time, ev) ~ x + offset(o), d)))
  expect_equal(SurvX:::.scan_short(c("abc", strrep("x", 40))), c("abc", paste0(strrep("x", 16), "...", strrep("x", 15))))
})
