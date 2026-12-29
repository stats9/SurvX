# assess_register(), the calibration band and autoplot() of assess().
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
.rb_data <- function(n = 300, seed = 5) {
  set.seed(seed)
  x <- rnorm(n); t1 <- rexp(n, 0.2 * exp(0.5 * x)); cc <- runif(n, 0, 8)
  data.frame(x = x, time = pmin(t1, cc), status = as.integer(t1 <= cc))
}

test_that("assess_register() makes assess() accept a model class it does not know", {
  d <- .rb_data()
  toy <- structure(list(rate = 0.2), class = "toy_model")
  expect_error(assess(toy, time = "time", status = "status", data = d, times = c(2, 4), measures = "brier"), "")
  on.exit(if ("toy_model" %in% assess_registered()) assess_unregister("toy_model"))
  fun <- function(object, newdata, times) 1 - exp(-outer(object$rate * exp(0.5 * newdata$x), times))
  expect_equal(assess_register("toy_model", fun), "toy_model")
  expect_true("toy_model" %in% assess_registered())
  a <- assess(toy, time = "time", status = "status", data = d, times = c(2, 4), measures = c("brier", "auc"))
  b <- assess(risk_input(fun(toy, d, c(2, 4)), times = c(2, 4)), time = "time", status = "status", data = d, measures = c("brier", "auc"))
  expect_equal(as.data.frame(a)[c("brier", "auc", "brier_se", "auc_se")], as.data.frame(b)[c("brier", "auc", "brier_se", "auc_se")])
  # a predict = given in the call takes precedence
  a2 <- assess(toy, time = "time", status = "status", data = d, times = c(2, 4), measures = "brier",
               predict = function(object, newdata, times) matrix(0.1, nrow(newdata), length(times)))
  expect_false(isTRUE(all.equal(as.data.frame(a2)$brier, as.data.frame(a)$brier)))
  expect_error(assess_register("toy_model", fun), "already registered")
  expect_silent(assess_register("toy_model", fun, replace = TRUE))
  # the score of the registry is used by the concordance index
  assess_register("toy_model", fun, score = function(object, newdata) newdata$x, replace = TRUE)
  ac <- assess(toy, time = "time", status = "status", data = d, times = c(2, 4), measures = "cindex")
  expect_equal(ac@concordance$concordance, cindex(d$x, d$time, d$status)$concordance, tolerance = 1e-12)
  expect_true(any(grepl("registered", ac@notes)))
  # a failing function is reported with the class
  assess_register("toy_model", function(object, newdata, times) stop("boom"), replace = TRUE)
  expect_error(assess(toy, time = "time", status = "status", data = d, times = 2, measures = "brier"), "registered with assess_register\\(\\) for class 'toy_model' failed: boom")
  expect_equal(assess_unregister("toy_model"), character(0))
  expect_error(assess_unregister("toy_model"), "not registered")
  expect_error(assess_register(1, fun), "one class name")
  expect_error(assess_register("a", 1), "must be a function")
})

test_that("the calibration band is a pointwise percentile bootstrap interval of the smooth curve", {
  d <- .rb_data(400)
  r <- risk_input(matrix(1 - exp(-3 * 0.2 * exp(0.5 * d$x)), ncol = 1), times = 3)
  a <- assess(r, time = "time", status = "status", data = d, measures = "calibration", calibration_band = 40, seed = 1)
  b <- attr(a@calibration[[1L]][[1L]], "band")
  expect_s3_class(b, "data.frame")
  expect_true(all(b$lower <= b$upper))
  expect_true(mean(b$lower <= b$observed & b$observed <= b$upper) > 0.8)
  expect_true(any(grepl("calibration band", a@notes)))
  a2 <- assess(r, time = "time", status = "status", data = d, measures = "calibration", calibration_band = 40, seed = 1)
  expect_identical(attr(a2@calibration[[1L]][[1L]], "band"), b)                      # the same seed gives the same band
  expect_null(attr(assess(r, time = "time", status = "status", data = d, measures = "calibration")@calibration[[1L]][[1L]], "band"))
  expect_error(assess(r, time = "time", status = "status", data = d, measures = "calibration", calibration_band = 5, seed = 1), "whole number >= 20")
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(a, "calibration"))
  # clusters are resampled whole, weights follow the resample
  cl <- rep(seq_len(80), each = 5)
  ac <- assess(r, time = "time", status = "status", data = d, measures = "calibration", calibration_band = 30, seed = 2, cluster = cl, weights = rep(1:2, length.out = 400))
  expect_s3_class(attr(ac@calibration[[1L]][[1L]], "band"), "data.frame")
})

test_that("autoplot() draws the six plots with ggplot2", {
  skip_if_not_installed("ggplot2")
  d <- .rb_data(300)
  r1 <- risk_input(1 - exp(-outer(0.2 * exp(0.5 * d$x), c(1, 2, 3))), times = c(1, 2, 3), label = "a")
  r2 <- risk_input(1 - exp(-outer(0.2 * exp(0.3 * d$x), c(1, 2, 3))), times = c(1, 2, 3), label = "b")
  a <- assess(list(a = r1, b = r2), time = "time", status = "status", data = d, measures = c("brier", "auc", "calibration"), calibration_band = 20, seed = 1)
  for (w in c("calibration", "brier", "auc", "risk")) expect_s3_class(ggplot2::autoplot(a, w), "ggplot")
  a1 <- assess(r1, time = "time", status = "status", data = d, times = 2, measures = c("roc", "decision"))
  for (w in c("roc", "decision")) expect_s3_class(ggplot2::autoplot(a1, w), "ggplot")
  expect_error(ggplot2::autoplot(a, "roc"), "ROC curve was not computed")
})
