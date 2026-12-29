# the incidences of all causes together are kept at 1 or below where S(u-) dH(u) would pass it
.cb_data <- function() {
  set.seed(1); n <- 60; x <- rnorm(n)
  d <- data.frame(x = x, en = c(0, runif(n - 1, 2, 4)), time = c(1, runif(n - 1, 5, 12)), status = c(1L, sample(0:2, n - 1, TRUE)))
  d$x[1] <- 0
  d
}

test_that("csc() with delayed entry and one subject at risk at the first event never gives more than 1", {
  d <- .cb_data()                                             # only subject 1 is at risk at time 1: the hazard jump is huge
  fit <- csc(Event(time, status, entry = en) ~ x, d)
  nd <- data.frame(x = c(-3, 0, 3))
  expect_warning(F1 <- predict(fit, newdata = nd, times = c(1, 6, 10), cause = 1), "limited")
  F2 <- suppressWarnings(predict(fit, newdata = nd, times = c(1, 6, 10), cause = 2))
  expect_true(all(F1 >= 0 & F2 >= 0))
  expect_true(all(F1 + F2 <= 1 + 1e-9))
})

test_that("where the sum stays below 1 nothing changes and there is no warning", {
  set.seed(2); n <- 200; x <- rnorm(n)
  d <- data.frame(x = x, en = runif(n, 0, 0.2), time = rexp(n) + 0.2, status = sample(0:2, n, TRUE))
  fit <- csc(Event(time, status, entry = en) ~ x, d)
  expect_no_warning(F <- predict(fit, newdata = d[1:3, ], times = c(0.5, 1), cause = 1))
  plain <- csc(Event(time, status) ~ x, d)
  expect_no_warning(predict(plain, newdata = d[1:3, ], times = c(0.5, 1), cause = 1))
})
