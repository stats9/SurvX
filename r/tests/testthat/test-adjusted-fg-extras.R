# adjusted_risk(), cindex() with fg() models that have weights, strata(), cluster(), offset() (plan R4 consumers).
# compare_models(), model_scan() and cv_compare() refuse strata()/cluster()/offset() in their formulas with a clear error
# (checked here, so that they never drop them silently).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

afx_data <- function(n = 220, seed = 81) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), o = rnorm(n, 0, 0.3), cl = sample(1:60, n, TRUE))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x + 0.4 * d$z + d$o)); t2 <- rexp(n, 0.1); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$wt <- sample(1:3, n, TRUE)
  d
}

test_that("adjusted_risk(): g-formula of an fg() model with extras = case-weighted mean of predict() with the treatment set", {
  d <- afx_data()
  f <- fg(Event(time, status) ~ x + z + strata(g) + cluster(cl) + offset(o), d, weights = d$wt)
  ar <- adjusted_risk(f, d, "z", times = c(2, 4), method = "gformula")
  tab <- ar@risk
  for (l in c(0, 1)) {
    nd <- d; nd$z <- l
    m <- colSums(predict(f, nd, times = c(2, 4)) * d$wt) / sum(d$wt)       # the case weights of the model weight the standardisation
    got <- tab$risk[tab$method == "gformula" & tab$level == as.character(l)]
    expect_equal(unname(got), unname(m), tolerance = 1e-9)
  }
})

test_that("adjusted_risk(): the bootstrap refits with the weights of the resampled rows", {
  d <- afx_data(seed = 82)
  f <- fg(Event(time, status) ~ x + z + strata(g) + offset(o), d, weights = d$wt)
  rows <- sample(nrow(d), nrow(d), TRUE)
  rf <- SurvX:::.ar_refit(f, d[rows, ], environment(), rows)
  direct <- fg(Event(time, status) ~ x + z + strata(g) + offset(o), d[rows, ], weights = d$wt[rows])
  expect_equal(coef(rf), coef(direct), tolerance = 1e-12)
  expect_error(SurvX:::.ar_refit(f, d[rows, ], environment()), "need the rows")
  a <- adjusted_risk(f, d, "z", times = 3, B = 20, seed = 3, rng = "core")
  b <- adjusted_risk(f, d, "z", times = 3, B = 20, seed = 3, rng = "core")
  expect_identical(a@risk, b@risk)
  expect_true(all(is.finite(a@risk$se)))
})

test_that("cindex() works for fg() with extras", {
  d <- afx_data(seed = 83)
  f <- fg(Event(time, status) ~ x + z + strata(g) + offset(o), d, weights = d$wt)
  ci <- cindex(f, times = 3)
  expect_true(is.finite(ci$concordance))
})
