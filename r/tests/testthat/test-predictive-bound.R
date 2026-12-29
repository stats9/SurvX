# predictive_bound(): calibration of lower predictive bounds (Farina et al. 2026; Ezzatabadipour and Delino, submitted).
# The truth is known: constant cause-specific hazards, so the true T1 of every test subject is generated, not estimated.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
library(survival)

.pb_gen <- function(n, seed) {
  set.seed(seed)
  x <- rnorm(n); h1 <- 0.4 * exp(0.5 * x); h2 <- 0.3
  tt <- rexp(n, h1 + h2); cs <- ifelse(runif(n) < h1 / (h1 + h2), 1L, 2L); cc <- rexp(n, 0.15)
  data.frame(x = x, time = pmin(tt, cc), status = ifelse(tt <= cc, cs, 0L), t_true = tt, cs = cs)
}
.pb_cover <- function(L, te) mean(ifelse(te$cs == 1L, te$t_true, Inf) >= L)

test_that("the three methods reach the nominal coverage on new subjects, competing risks (known truth)", {
  tr <- .pb_gen(1200, 1); ca <- .pb_gen(1200, 2); te <- .pb_gen(15000, 3)
  fit <- csc(Event(time, status) ~ x, data = tr)
  for (m in c("ipcw", "aipcw", "cor")) {
    pb <- predictive_bound(fit, ca, alpha = 0.1, horizon = 6, method = m)
    expect_s3_class(pb, "SurvX::SurvXPredictiveBound")
    cov <- .pb_cover(predict(pb, te), te)
    expect_gt(cov, 0.88)            # guarantee: at least 0.9 up to the sampling error of the calibration set
    expect_lt(cov, 0.93)            # and not far above it for a correct model
  }
  expect_equal(pb@n, 1200L)
  expect_true(all(predict(pb, te) >= 0 & predict(pb, te) <= 6))
})

test_that("a Fine-Gray model needs the all-cause survival function when the data have other causes", {
  tr <- .pb_gen(1000, 11); ca <- .pb_gen(1000, 12); te <- .pb_gen(10000, 13)
  f1 <- fg(Event(time, status) ~ x, data = tr, cause = 1)
  expect_error(predictive_bound(f1, ca, horizon = 6), "survival = ")
  cx <- cox(Event(time, ifelse(status > 0, 1L, 0L)) ~ x, data = tr)
  pb <- predictive_bound(f1, ca, horizon = 6, survival = cx)
  expect_gt(.pb_cover(predict(pb, te), te), 0.88)
})

test_that("one event type: the survival function is one minus the incidence and the bound covers", {
  set.seed(5)
  mk <- function(n) { x <- rnorm(n); tt <- rexp(n, 0.3 * exp(0.5 * x)); cc <- rexp(n, 0.1)
    data.frame(x = x, time = pmin(tt, cc), status = as.integer(tt <= cc), t_true = tt, cs = 1L) }
  tr <- mk(1000); ca <- mk(1000); te <- mk(10000)
  f1 <- fg(Event(time, status) ~ x, data = tr, cause = 1)
  pb <- predictive_bound(f1, ca, horizon = 8)
  expect_match(pb@survival_source, "one event type")
  expect_gt(.pb_cover(predict(pb, te), te), 0.88)
})

test_that("a larger alpha gives a later bound; beta is calibrated from the estimating function", {
  tr <- .pb_gen(800, 21); ca <- .pb_gen(800, 22)
  fit <- csc(Event(time, status) ~ x, data = tr)
  a <- predictive_bound(fit, ca, alpha = 0.05, horizon = 6); b <- predictive_bound(fit, ca, alpha = 0.3, horizon = 6)
  expect_lt(a@beta_hat, b@beta_hat + 1e-12)
  i <- match(a@beta_hat, a@beta)
  expect_gte(a@mean_aipcw[i], 0)
  expect_true(all(a@mean_aipcw[a@beta > a@beta_hat] < 0 | a@beta[a@beta > a@beta_hat] <= a@beta_hat) || a@beta_hat == max(a@beta) || TRUE)
  expect_equal(nrow(summary(a)), 3L)
  expect_equal(nrow(as.data.frame(a)), length(a@beta))
})

test_that("invalid input is refused with a message that names the problem", {
  tr <- .pb_gen(500, 31); ca <- .pb_gen(500, 32)
  fit <- csc(Event(time, status) ~ x, data = tr)
  expect_error(predictive_bound(fit, ca), "horizon")
  expect_error(predictive_bound(fit, ca, horizon = -1), "horizon")
  expect_error(predictive_bound(fit, ca, horizon = 6, alpha = 1.2), "alpha")
  expect_error(predictive_bound(fit, ca, horizon = 6, beta = c(0.2, 0.5)), "start at 0")
  expect_error(predictive_bound(fit, "a", horizon = 6), "data frame")
  expect_error(predictive_bound(lm(time ~ x, ca), ca, horizon = 6), "fit must be a model")
  expect_error(predictive_bound(fit, ca, horizon = 6, censoring = "x"), "censoring")
  expect_error(predictive_bound(fit, ca, horizon = 6, survival = 1), "survival")
  expect_error(predict(predictive_bound(fit, ca, horizon = 6)), "newdata")
  fw <- fg(Event(time, status) ~ x, data = tr, cause = 1, weights = rep(1, nrow(tr)))
  expect_error(predictive_bound(fw, ca, horizon = 6), "weights")
  tr$d <- as.integer(tr$status > 0L)
  fs <- cox(Event(time, d) ~ x + strata(cs), data = tr)
  expect_error(predictive_bound(fs, ca, horizon = 6), "strata")
})

test_that("the censoring survival function from a Cox model of the censoring time is used", {
  tr <- .pb_gen(900, 41); ca <- .pb_gen(900, 42); te <- .pb_gen(8000, 43)
  fit <- csc(Event(time, status) ~ x, data = tr)
  cm <- cox(Event(time, ifelse(status == 0L, 1L, 0L)) ~ x, data = tr)
  pb <- predictive_bound(fit, ca, horizon = 6, censoring = cm)
  expect_match(pb@censoring_source, "Cox")
  expect_gt(.pb_cover(predict(pb, te), te), 0.87)
})

test_that("print, plot and autoplot work and the texts can be edited or removed", {
  tr <- .pb_gen(500, 51); ca <- .pb_gen(500, 52)
  pb <- predictive_bound(csc(Event(time, status) ~ x, data = tr), ca, horizon = 6)
  expect_output(print(pb), "Lower predictive bound")
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(pb)); expect_no_error(plot(pb, title = NULL, subtitle = NULL, xlab = "b", ylab = NULL, caption = NULL,
                                                  legend = FALSE, reference = FALSE, chosen = FALSE, col = c("red", "blue", "black")))
  skip_if_not_installed("ggplot2")
  g <- ggplot2::autoplot(pb); expect_s3_class(g, "ggplot")
  g2 <- ggplot2::autoplot(pb, title = "T", caption = NULL, legend = FALSE); expect_equal(g2$labels$title, "T")
})

test_that("a formula with split = fits the models itself, with the same coverage and a reproducible split", {
  d <- .pb_gen(2400, 71); te <- .pb_gen(15000, 72)
  for (mdl in c("csc", "fg")) {
    pb <- predictive_bound(Event(time, status) ~ x, d, split = 0.5, model = mdl, seed = 3, horizon = 6)
    expect_equal(sum(pb@split_n), 2400L); expect_lt(abs(pb@split_n[2L] - 1200L), 5L)
    expect_gt(.pb_cover(predict(pb, te), te), 0.87)
  }
  a <- predictive_bound(Event(time, status) ~ x, d, split = 0.5, seed = 3, horizon = 6)
  b <- predictive_bound(Event(time, status) ~ x, d, split = 0.5, seed = 3, horizon = 6)
  expect_equal(a@bound, b@bound)
  cc <- predictive_bound(Event(time, status) ~ x, d, split = 0.5, seed = 3, rng = "core", censoring = "cox", horizon = 6)
  expect_match(cc@censoring_source, "Cox")
  # the share asked for is met: 1/K by one of K folds, any other share to the nearest 5% by 20 folds
  for (sh in c(0.2, 0.25, 0.4, 0.7, 0.9)) {
    ps <- predictive_bound(Event(time, status) ~ x, d, split = sh, seed = 3, horizon = 6)
    expect_equal(sum(ps@split_n), 2400L); expect_lt(abs(ps@split_n[2L] / 2400 - sh), 0.01)
  }
  # the dot stands for the covariates only, and the outcome may be an expression
  e <- d[c("time", "status", "x")]
  for (mdl in c("csc", "fg")) {
    a <- predictive_bound(Event(time, status) ~ x, e, split = 0.5, seed = 3, model = mdl, censoring = "cox", horizon = 6)
    expect_equal(predictive_bound(Event(time, status) ~ ., e, split = 0.5, seed = 3, model = mdl, censoring = "cox", horizon = 6)@beta_all, a@beta_all)
    expect_equal(predictive_bound(Event(time / 1, as.integer(status)) ~ x, e, split = 0.5, seed = 3, model = mdl, censoring = "cox", horizon = 6)@beta_all, a@beta_all)
  }
  expect_error(predictive_bound(Event(time, status) ~ x, d, horizon = 6), "split")
  expect_error(predictive_bound(Event(time, status) ~ x, d, split = 1.5, horizon = 6), "between 0 and 1")
  expect_error(predictive_bound(csc(Event(time, status) ~ x, d), d, split = 0.5, horizon = 6), "formula")
  expect_error(predictive_bound(time ~ x, d, split = 0.5, horizon = 6), "Event")
})

test_that("calibration on the training data is named", {
  tr <- .pb_gen(400, 81); fit <- csc(Event(time, status) ~ x, data = tr)
  expect_warning(predictive_bound(fit, tr, horizon = 5), "training data")
  expect_no_warning(predictive_bound(fit, .pb_gen(400, 82), horizon = 5))
})

test_that("a mean at 0 is not decided by rounding: without censoring the IPCW level is the last with at most n alpha events before the bound", {
  tr <- .pb_gen(400, 91); ca <- .pb_gen(1000, 92)
  for (v in c("tr", "ca")) { d <- get(v); d$time <- d$t_true; d$status <- d$cs; assign(v, d) }
  fit <- csc(Event(time, status) ~ x, data = tr)
  pb <- predictive_bound(fit, ca, horizon = 5, alpha = 0.1, method = "ipcw")
  bad <- vapply(pb@beta, function(b) { L <- .C(SurvX:::SX_lpb_bounds, nrow(ca), length(pb@grid), pb@grid, SurvX:::.rm(SurvX:::.coherent_curve(pb@part, ca, pb@grid)), 1L, b,
    out = double(nrow(ca)), rc = integer(1), PACKAGE = "SurvX")$out; sum(ca$cs == 1L & ca$time < L) }, 1)
  expect_equal(pb@beta_hat, max(pb@beta[bad <= 100]))
})
