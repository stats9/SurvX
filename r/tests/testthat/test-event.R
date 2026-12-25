test_that("Event() builds, subsets and prints", {
  y <- Event(c(1, 2, 3, 4, 5), c(0L, 1L, 2L, 1L, 0L))
  expect_s3_class(y, "SurvXEvent")
  expect_s3_class(y[2:4], "SurvXEvent")
  expect_identical(nrow(unclass(y[2:4])), 3L)
  expect_output(print(y))
  expect_false(any(is.na(y)))
})

test_that("Event() in a formula gives the same fit as the data columns", {
  d <- sim_cr()
  f1 <- fg(Event(time, status) ~ x + z, d)
  d2 <- d; names(d2)[1:4] <- c("t", "a", "b", "s")
  f2 <- fg(Event(t, s) ~ a + b, d2)
  expect_close(coef(f1), coef(f2), 1e-12)
})

test_that("times that differ only by rounding are tied, as in survival (timefix)", {
  set.seed(5)
  n <- 200
  t0 <- round(rexp(n), 3)
  t <- t0 * (1 + sample(c(0, 1e-12), n, replace = TRUE))      # rounding-level differences
  d <- data.frame(time = t, status = rbinom(n, 1, 0.7), x = rnorm(n))
  y <- unclass(Event(d$time, d$status))
  expect_identical(length(unique(y[, "time"])), length(unique(t0)))
  y0 <- unclass(Event(d$time, d$status, timefix = FALSE))
  expect_identical(y0[, "time"], d$time)
  # survival merges the same values
  k <- km(Event(time, status) ~ 1, d)
  s <- survival::survfit(survival::Surv(time, status) ~ 1, data = d)
  expect_identical(sum(as.data.frame(k)$n.event > 0), sum(s$n.event > 0))
  f <- cox(Event(time, status) ~ x, d)
  r <- survival::coxph(survival::Surv(time, status) ~ x, data = d)
  expect_close(coef(f), coef(r), 1e-8)
  expect_close(residuals(f), residuals(r), 1e-8)
})

test_that("timefix keeps entry < time", {
  expect_error(Event(c(1, 2), c(1, 1), entry = c(1 - 1e-15, 0)), "rounding error|smaller than time")
})

test_that("the rule for tied times does not depend on the unit of time or on the other times", {
  set.seed(6)
  n <- 300
  x <- rnorm(n); tm <- rexp(n, exp(0.7 * x)); st <- rbinom(n, 1, 0.8)
  time_of <- function(t, ...) unclass(Event(t, rep(1, length(t)), ...))[, "time"]
  for (k in c(1e-12, 1e-6, 1, 1e6, 1e12)) {
    expect_identical(time_of(tm * k), tm * k)                                     # distinct times stay distinct
    near <- c(tm, tm * (1 + 1e-12)) * k
    expect_equal(length(unique(time_of(near))), n)                            # rounding error is removed in every unit
  }
  expect_identical(time_of(c(tm, 1e9)), c(tm, 1e9))                               # one very long follow-up
  expect_identical(time_of(c(0.1 + 0.2, 0.3)), c(0.3, 0.3))
  expect_identical(time_of(c(0, 2020.3 - 2020.1 - 0.2, 3, 5, 6)), c(0, 0, 3, 5, 6))
  expect_identical(time_of(c(0, 1e-6, 3, 5, 6)), c(0, 1e-6, 3, 5, 6))
  run <- 1 + (0:5) * 1e-8                                                          # a run of close values does not grow into a chain
  expect_identical(length(unique(time_of(run))), 3L)
  # the coefficients of a Cox model are the same in every unit; survival agrees when its own rule is switched off
  b <- coef(cox(Event(tm, st) ~ x, data.frame(tm, st, x)))
  b2 <- coef(cox(Event(tm, st) ~ x, data.frame(tm = tm * 1e-9, st, x)))
  r <- survival::coxph(survival::Surv(tm, st) ~ x, data = data.frame(tm = tm * 1e-9, st, x), control = survival::coxph.control(timefix = FALSE))
  expect_close(b2, b, 1e-10)
  expect_close(b2, coef(r), 1e-8)
})
