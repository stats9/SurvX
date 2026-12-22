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
