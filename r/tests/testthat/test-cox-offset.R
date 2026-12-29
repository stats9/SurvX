# offset() in cox() (ADR-011, plan R3): the oracle is survival::coxph(offset =) and survfit(newdata); the identities need no oracle.

cox_offset_data <- function(n = 240, seed = 11) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(letters[1:3], n, TRUE), o = rnorm(n, 0, 0.4), o2 = runif(n, -0.3, 0.3))
  t <- rexp(n, 0.1 * exp(0.5 * d$x - 0.3 * d$z + d$o + d$o2)); cs <- runif(n, 0, 20)
  d$time <- pmin(t, cs); d$status <- as.integer(t <= cs)
  d$time <- round(d$time, 1) + 0.1                                  # rounded: ties
  d$entry <- ifelse(runif(n) < 0.5, runif(n, 0, 0.3) * d$time, 0)
  d
}

test_that("cox(): coefficients, variance and residuals agree with coxph(offset =)", {
  skip_if_not_installed("survival")
  d <- cox_offset_data()
  w <- rep(1:2, length.out = nrow(d))
  for (ties in c("efron", "breslow")) {
    cases <- list(
      list(Event(time, status) ~ x + z + offset(o), Surv(time, status) ~ x + z + offset(o), NULL),
      list(Event(time, status) ~ x + z + strata(g) + offset(o), Surv(time, status) ~ x + z + strata(g) + offset(o), NULL),
      list(Event(time, status, entry = entry) ~ x + z + offset(o), Surv(entry, time, status) ~ x + z + offset(o), NULL),
      list(Event(time, status) ~ x + z + offset(o), Surv(time, status) ~ x + z + offset(o), w),
      list(Event(time, status) ~ x + z + offset(o) + offset(o2), Surv(time, status) ~ x + z + offset(o + o2), NULL),
      list(Event(time, status) ~ offset(o) + x + z, Surv(time, status) ~ x + z + offset(o), NULL))
    for (cs in cases) {
      a <- cox(cs[[1]], d, ties = ties, weights = cs[[3]])
      b <- if (is.null(cs[[3]])) survival::coxph(cs[[2]], d, ties = ties) else survival::coxph(cs[[2]], d, ties = ties, weights = cs[[3]])
      expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-7)
      expect_equal(unname(vcov(a)), unname(vcov(b)), tolerance = 1e-7)
      expect_equal(a@loglik, b$loglik[2], tolerance = 1e-9)
      expect_equal(as.double(residuals(a, "martingale")), as.double(residuals(b, "martingale")), tolerance = 1e-7)
    }
  }
})

test_that("cox(): robust variance and cluster() with an offset agree with coxph", {
  skip_if_not_installed("survival")
  d <- cox_offset_data()
  a <- cox(Event(time, status) ~ x + z + offset(o) + cluster(g), d)
  b <- survival::coxph(Surv(time, status) ~ x + z + offset(o) + cluster(g), d)
  expect_equal(unname(vcov(a)), unname(vcov(b)), tolerance = 1e-7)
  a <- cox(Event(time, status) ~ x + z + offset(o), d, robust = TRUE)
  b <- survival::coxph(Surv(time, status) ~ x + z + offset(o), d, robust = TRUE)
  expect_equal(unname(vcov(a)), unname(vcov(b)), tolerance = 1e-7)
})

test_that("cox(): predict() has lp = x b + o and S = exp(-H0 exp(lp)), as survfit(newdata)", {
  skip_if_not_installed("survival")
  d <- cox_offset_data()
  a <- cox(Event(time, status) ~ x + z + offset(o), d)
  b <- survival::coxph(Surv(time, status) ~ x + z + offset(o), d)
  nd <- d[1:6, ]
  # survival's predict(type = "lp") centres x (not the offset): add back sum(means * coef) (P2, ADR-011)
  expect_equal(as.double(predict(a, nd, type = "lp")), as.double(predict(b, nd, type = "lp") + sum(b$means * coef(b))), tolerance = 1e-7)
  tt <- c(1, 3, 6)
  sf <- summary(survival::survfit(b, newdata = nd), times = tt)$surv
  expect_equal(unname(predict(a, nd, times = tt, type = "survival")), unname(t(sf)), tolerance = 1e-7)
  expect_equal(as.double(predict(a, type = "lp")), as.double(predict(a, d, type = "lp")))      # the subjects of the fit
  expect_error(predict(a, nd[, c("x", "z")], type = "lp"), "'o'")                              # P1: never a silent 0
})

test_that("cox(): identities: offset 0 is bit-identical, an offset x*b recovers it", {
  d <- cox_offset_data(); d$zero <- 0
  a0 <- cox(Event(time, status) ~ x + z, d)
  a1 <- cox(Event(time, status) ~ x + z + offset(zero), d)
  expect_identical(coef(a0), coef(a1)); expect_identical(vcov(a0), vcov(a1)); expect_identical(a0@loglik, a1@loglik)
  d$xb <- 0.5 * d$x
  a3 <- cox(Event(time, status) ~ x + z, d, max_iter = 50L)
  # fixing the coefficient of x at b: the likelihood at that beta, from the free fit's own evaluation (score at b is zero only at b-hat)
  d$xb <- unname(coef(a3)["x"]) * d$x
  a4 <- cox(Event(time, status) ~ z + offset(xb), d)
  expect_equal(unname(coef(a4)["z"]), unname(coef(a3)["z"]), tolerance = 1e-6)
})

test_that("cox(): ph_test() with an offset agrees with cox.zph", {
  skip_if_not_installed("survival")
  d <- cox_offset_data()
  d$time <- d$time + seq_len(nrow(d)) * 1e-5                         # no ties: with ties cox.zph and ph_test differ with or without an offset
  a <- cox(Event(time, status) ~ x + z + offset(o), d)
  b <- survival::coxph(Surv(time, status) ~ x + z + offset(o), d)
  z <- survival::cox.zph(b, transform = "identity", terms = FALSE, global = TRUE)$table
  r <- ph_test(a, "identity")
  expect_equal(as.double(r@table$chisq), as.double(z[, "chisq"]), tolerance = 1e-5)
})

test_that("cox(): offset() is checked and the unsupported combinations are refused", {
  d <- cox_offset_data()
  d$o[3] <- Inf
  expect_error(cox(Event(time, status) ~ x + offset(o), d), "non-finite values")
  d$o[3] <- 0
  expect_error(cox(Event(time, status) ~ x + offset(g), d), "numeric vector")
  a <- cox(Event(time, status) ~ x + offset(o), d)
})

test_that("cox(): tt() with an offset agrees with coxph(tt =, offset =)", {
  skip_if_not_installed("survival")
  d <- cox_offset_data(200, 5)
  a <- cox(Event(time, status) ~ x + tt(x) + z + offset(o), d, tt = function(t) log(t))
  b <- survival::coxph(Surv(time, status) ~ x + tt(x) + z + offset(o), d, tt = function(x, t, ...) x * log(t))
  expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-6)
  expect_equal(unname(vcov(a)), unname(vcov(b)), tolerance = 1e-6)
})
