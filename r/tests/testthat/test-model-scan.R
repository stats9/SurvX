skip_on_cran()   # time on CRAN; the continuous integration runs every test file
scan_single_data <- function(n = 240, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n))
  t <- rweibull(n, 1.4, exp(1 - 0.5 * d$x + 0.3 * d$z)); cens <- runif(n, 0, 5)
  d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
  d
}

test_that("model_scan() for one event type: table, ranking and methods", {
  d <- scan_single_data()
  sc <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3)
  expect_true(S7::S7_inherits(sc, ModelScan))
  tab <- as.data.frame(sc)
  expect_true(all(c("model", "ibs_cv", "ipa_cv", "auc_cv", "calib_cv", "aic", "delta_aic", "rank", "se_diff", "equivalent", "checks") %in% names(tab)))
  expect_true("Cox" %in% tab$model)
  expect_gte(sum(tab$fitted), 5L)
  ok <- tab[is.finite(tab$ibs_cv), ]
  expect_equal(min(ok$rank), 1L)
  expect_true(all(ok$ibs_cv > 0 & ok$ibs_cv < 0.25))
  expect_true(all(is.na(tab$aic[tab$model == "Cox"])))                 # partial likelihood: no AIC
  expect_true(any(is.finite(tab$aic)))
  expect_true(all(ok$equivalent[ok$rank == 1L]))
  expect_output(print(sc), "Model scan: one event type")
  expect_output(summary(sc), "NOTE: confidence intervals")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_error(plot(sc), NA)
})

test_that("model_scan() restores the random number generator and is reproducible", {
  d <- scan_single_data()
  set.seed(42); u0 <- runif(1)
  set.seed(42); a <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3, seed = 7); u1 <- runif(1)
  expect_identical(u0, u1)
  b <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3, seed = 7)
  expect_equal(a@table$ibs_cv, b@table$ibs_cv)
})

test_that("model_scan() for competing risks and goal = 'effect'", {
  set.seed(2); n <- 400; g <- factor(sample(c("A", "B", "C"), n, TRUE))
  t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8); time <- pmin(t1, t2, cens)
  d2 <- data.frame(g, time, status = ifelse(time == cens, 0, ifelse(t1 < t2, 1, 2)))
  sc <- model_scan(Event(time, status) ~ g, d2, cause = 1, goal = "effect", depth = "quick", folds = 3)
  tab <- as.data.frame(sc)
  expect_identical(sc@type, "competing")
  expect_true(all(c("cause-specific Cox", "Fine-Gray") %in% tab$model))
  expect_true(all(is.na(tab$aic[tab$model %in% c("cause-specific Cox", "Fine-Gray")])))
  expect_true(!is.null(sc@effects) && nrow(sc@effects) > 0)
  expect_output(summary(sc), "Effects of the covariates")
  f <- tempfile(fileext = ".html")
  report(sc, file = f)
  expect_true(file.exists(f))
  h <- readLines(f)
  expect_true(any(grepl("data:image/png;base64", h)))
  expect_true(any(grepl("Graf E", h)))
})

test_that("model_scan() checks its input", {
  d <- scan_single_data()
  expect_error(model_scan(Event(time, status) ~ 1, d), "at least one covariate")
  expect_error(model_scan(Event(time, status) ~ x, d, folds = 1), "at least 2")
  expect_error(model_scan(Event(time, status) ~ x, d, cause = 2), "cause must be 1")
})

test_that("the base64 encoder of report() is correct", {
  expect_identical(SurvX:::.b64(charToRaw("Man")), "TWFu")
  expect_identical(SurvX:::.b64(charToRaw("Ma")), "TWE=")
  expect_identical(SurvX:::.b64(charToRaw("M")), "TQ==")
  expect_identical(SurvX:::.b64(charToRaw("hello world")), "aGVsbG8gd29ybGQ=")
})

test_that("the printed ranking is in the order of the score and explains itself", {
  set.seed(8); d <- data.frame(x = rnorm(250), z = rnorm(250)); d$time <- rexp(250, exp(0.6 * d$x)); d$status <- rbinom(250, 1, 0.7)
  sc <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3, seed = 1, rng = "core"); ok <- sc@table[is.finite(sc@table$ibs_cv), ]
  expect_false(is.unsorted(ok$ibs_cv)); out <- paste(capture.output(print(sc)), collapse = "\n")
  for (k in c("near best", "from best (SE)", "IPA %", "Reading", "Columns", "one standard error")) expect_match(out, k, fixed = TRUE)
  late <- suppressWarnings(model_scan(Event(time, status) ~ x, d, depth = "quick", folds = 3, seed = 1, rng = "core", horizon = 1000))
  out <- paste(capture.output(print(late)), collapse = "\n"); expect_match(out, "NOT RELIABLE", fixed = TRUE); expect_false(grepl("Best prediction", out, fixed = TRUE))
})

test_that("the checks test proportional hazards of Cox and Fine-Gray models and name what is not tested", {
  set.seed(5); n <- 600; x <- rnorm(n); a <- rexp(n, 0.3 * exp(0.2 * x)); b <- 1.5 * rexp(n)^exp(0.8 * x)      # the effect of x on cause 2 changes with time
  cc <- runif(n, 0, 6); d <- data.frame(x = x, time = pmin(a, b, cc), status = ifelse(cc < pmin(a, b), 0L, ifelse(a < b, 1L, 2L)))
  sc <- model_scan(Event(time, status) ~ x, d, cause = 2, families = c("csc", "fg", "directcif", "cif_coherent", "rforest"), depth = "quick", folds = 2, seed = 1, rng = "core")
  tab <- as.data.frame(sc); of <- function(m) tab$checks[tab$model == m]
  expect_match(of("Fine-Gray"), "PH doubtful"); expect_match(of("cause-specific Cox"), "PH doubtful")
  p <- ph_test(sc@fits[["Fine-Gray"]])@table; expect_lt(p$p[p$term == "GLOBAL"], 0.05)
  expect_match(of("coherent Fine-Gray"), "PH doubtful")
  expect_match(of("cause-specific Weibull"), "constant effects not tested", fixed = TRUE)
  dc <- tab$checks[startsWith(tab$model, "direct ")]; expect_gt(length(dc), 1L); expect_true(all(grepl("constant effects not tested", dc)))
  expect_equal(tab$checks[tab$model == "random forest"], "ok")
  out <- paste(capture.output(print(sc)), collapse = " ")
  expect_match(out, "not a finding"); expect_false(grepl('fits\\[\\["coherent', out))
  # models without covariates assume no constant effect
  e <- as.data.frame(model_scan(Event(time, as.integer(status > 0)) ~ offset(0 * x), d, depth = "quick", folds = 2, seed = 1, rng = "core"))
  expect_false(any(grepl("constant effects", e$checks)))
})
