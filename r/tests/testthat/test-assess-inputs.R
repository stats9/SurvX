skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# assess(): refitting by the bootstrap, the concordance index of a csc() fit and the messages for objects that are not models

ai_data <- function(n = 300L, seed = 1L) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n))
  d$time <- rexp(n, exp(0.5 * d$x)) + 0.01
  d$status <- sample(0:2, n, TRUE, c(0.3, 0.45, 0.25))
  d$ev <- as.integer(d$status == 1)
  d
}

test_that("bootstrap validation works with one time and with several (integrated Brier score included)", {
  d <- ai_data()
  cx <- cox(Event(time, ev) ~ x, d)
  fitfun <- function(data) cox(Event(time, ev) ~ x, data)
  one <- assess(cx, data = d, times = 0.5, validation = "bootstrap", B = 20, seed = 1, fit = fitfun)@validation$table
  two <- assess(cx, data = d, times = c(0.3, 0.5), validation = "bootstrap", B = 20, seed = 1, fit = fitfun)
  expect_true("ibs" %in% two@measures)
  tab <- two@validation$table
  expect_false(anyNA(one[, c("brier_validated", "ipa_validated", "auc_validated")]))
  expect_false(anyNA(tab[, c("brier_validated", "ipa_validated", "auc_validated")]))
  # the same resamples give the same value at a time whether it is evaluated alone or with others
  expect_equal(tab$auc_validated[2L], one$auc_validated, tolerance = 1e-12)
  expect_equal(tab$brier_validated[2L], one$brier_validated, tolerance = 1e-12)
})

test_that("the concordance index of a csc() fit ranks by the linear predictor of the cause", {
  d <- ai_data()
  cs <- csc(Event(time, status) ~ x, d)
  for (k in 1:2) {
    a <- assess(cs, data = d, times = 0.5, cause = k, measures = "cindex")
    lp <- d$x * cs@models[[k]]$coefficients[[1L]]
    expect_equal(a@concordance$concordance, cindex(lp, d$time, d$status, cause = k)$concordance, tolerance = 1e-12)
    expect_true(any(grepl("cause-specific hazard model of cause", a@notes)))
  }
  expect_true("cindex" %in% assess(cs, data = d, times = 0.5)@measures)
})

test_that("assess() names the objects that are not models", {
  d <- ai_data()
  sim <- sim_surv(100, causes = list(list(baseline = "exponential", rate = 1)), seed = 1)
  expect_error(assess(sim, times = 0.5), "result of sim_surv\\(\\).*fit a model to x\\$data")
  f1 <- fg(Event(time, status) ~ x, d)
  f2 <- fg(Event(time, status) ~ x, d, cause = 2)
  co <- cif_coherent(f1, f2, newdata = d[1:3, , drop = FALSE], times = 0.5)
  expect_error(assess(co, data = d, times = 0.5), "result of cif_coherent\\(\\).*risk_input")
})

test_that("gray_test() and logrank_test() given a formula say what to use", {
  d <- ai_data()
  expect_error(gray_test(Event(time, status) ~ x, d), "takes vectors.*aj\\(")
  expect_error(logrank_test(Event(time, ev) ~ x, d), "takes vectors.*km\\(")
})
test_that("new data with one level, missing values in a second model, names of the sources", {
  set.seed(8); n <- 300
  d <- data.frame(x = rnorm(n), g = factor(rep(c("a", "b"), length.out = n)), z = rnorm(n))
  t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1); cs <- runif(n, 1, 10)
  d$time <- pmin(t1, t2, cs); d$status <- ifelse(d$time == cs, 0L, ifelse(d$time == t1, 1L, 2L))
  a <- fg(Event(time, status) ~ x + g, d); b <- fg(Event(time, status) ~ z, d)
  r <- assess(a, data = d[d$g == "a", ], times = 2, measures = "brier")
  p <- predict(a, d[d$g == "a", ], times = 2)[, 1L]
  expect_equal(r@table$brier, unname(brier_score(d$time[d$g == "a"], d$status[d$g == "a"], p, 2)["brier"]), tolerance = 1e-14)
  expect_equal(r@labels, "FineGrayFit")
  dn <- d; dn$z[1:4] <- NA
  r <- assess(list(a, b), data = dn, times = 2, measures = "brier")
  expect_equal(r@n, n - 4L); expect_match(r@notes, "4 subjects with a missing value", all = FALSE)
  expect_equal(r@table$brier, assess(list(a, b), data = d[-(1:4), ], times = 2, measures = "brier")@table$brier, tolerance = 1e-14)
  expect_equal(r@labels, c("FineGrayFit 1", "FineGrayFit 2"))
  expect_equal(eval(r@settings$beyond %||% "warn"), "warn")
  # the check of the censoring: a column that is the status under another coding, or numbers the subjects, is not used
  d$event <- d$status > 0; d$id <- seq_len(n)
  k <- assess(a, data = d, times = 2, measures = "brier")@censoring$check
  expect_equal(k$df, 3L)
  expect_error(assess(a, times = 2, censoring = ~ .), "name the columns")
  expect_error(assess(a, times = 2, censoring = ~ x + I(2 * x)), "linear combination")
  expect_error(assess(a, times = 2, calibration_band = 5), "calibration_band must be 0")
  expect_error(plot(assess(a, times = c(2, 4)), time = c(2, 4)), "time must be one of")
  expect_warning(assess(a, times = c(2, 1000)), "UNRELIABLE")
  expect_equal(sum(vapply(testthat::capture_warnings(assess(a, times = c(2, 1000))), nchar, 1L) > 0), 1L)
})

test_that("predictive values and their intervals stay within 0 and 1, and an undefined one is missing alone", {
  set.seed(1); n <- 300; x <- rnorm(n); a <- rexp(n, 0.3 * exp(0.8 * x)); b <- rexp(n, 0.2); e <- runif(n, 0, 6)
  d <- data.frame(time = pmin(a, b, e), x = x); d$status <- ifelse(d$time == e, 0L, ifelse(a < b, 1L, 2L))
  f <- fg(Event(time, status) ~ x, d); low <- min(predict(f, d, times = 2)) / 2
  r <- assess(f, data = d, times = 2, measures = c("brier", "threshold"), cutoffs = c(low, 0.3), B = 30, seed = 1, rng = "core", validation = "bootstrap")
  v <- as.data.frame(r, what = "threshold"); u <- as.matrix(v[, vapply(v, is.numeric, NA)]); u <- u[, colnames(u) != "time"]
  expect_true(all(u >= 0 & u <= 1, na.rm = TRUE))
  w <- as.data.frame(r, what = "validation_threshold"); expect_equal(nrow(w), 2L)
  expect_true(is.finite(r@validation$table$brier_corrected %||% r@validation$table[[grep("brier", names(r@validation$table))[2L]]]))
  z <- roc_curve(f, data = d, times = 2); expect_true(is.object(z))
})

test_that("terms without a meaning in the censoring model, and the generator of the band", {
  set.seed(2); n <- 200; d <- data.frame(x = rnorm(n), g = rep(1:20, 10)); a <- rexp(n, 0.4 * exp(d$x)); e <- runif(n, 0, 5)
  d$time <- pmin(a, e); d$event <- as.integer(a <= e); f <- cox(Event(time, event) ~ x, d)
  for (k in c("cluster(g)", "frailty(g)", "tt(x)", "offset(x)"))
    expect_error(assess(f, data = d, times = 2, censoring = stats::as.formula(paste("~ x +", k))), paste0(sub("[(].*", "", k), "() has no meaning in a model for the censoring distribution"), fixed = TRUE)
  b <- attr(assess(f, data = d, times = 2, measures = "calibration", calibration_band = 20, seed = 4, rng = "core")@calibration[[1L]][[1L]], "band")
  s <- attr(calibration(d$time, d$event, 1 - predict(f, d, times = 2, type = "survival")[, 1L], 2, band = 20, seed = 4, rng = "core"), "band")
  expect_equal(b$lower, s$lower, tolerance = 1e-12)
  expect_error(assess(f, data = d, times = 2, measures = "threshold", cutoffs = 0.2, B = 5), "B, the number of bootstrap replicates", fixed = TRUE)
})

test_that("the caption of the calibration figure names only what is drawn", {
  set.seed(3); n <- 200; d <- data.frame(x = rnorm(n)); a <- rexp(n, 0.4 * exp(d$x)); e <- runif(n, 0, 5)
  d$time <- pmin(a, e); d$event <- as.integer(a <= e); r <- assess(cox(Event(time, event) ~ x, d), data = d, times = 2)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (l in list(list(), list(points = FALSE), list(smooth = FALSE), list(reference = FALSE))) expect_silent(do.call(plot, c(list(r), l)))
  skip_if_not_installed("ggplot2")
  cap <- function(...) { p <- ggplot2::autoplot(r, what = "calibration", ...); expect_silent(ggplot2::ggplot_build(p)); paste(p$labels$caption, collapse = " ") }
  all <- cap(); expect_false(identical(all, cap(points = FALSE))); expect_false(identical(all, cap(smooth = FALSE))); expect_false(identical(all, cap(reference = FALSE)))
})
