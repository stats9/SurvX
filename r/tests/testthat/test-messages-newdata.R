# Messages for objects and data that a function cannot take (project rule 13): the message names the cause and the
# remedy, never an internal error.

mk <- function(n = 200) {
  set.seed(11)
  d <- data.frame(g = factor(sample(c("a", "b"), n, TRUE)), x = rnorm(n), w = runif(n, 0.5, 2))
  t1 <- rexp(n, 0.3 * exp(0.5 * d$x)); t2 <- rexp(n, 0.2); cc <- runif(n, 0, 6)
  d$time <- pmin(t1, t2, cc)
  d$st1 <- as.integer(t1 <= pmin(t2, cc))
  d$status <- ifelse(pmin(t1, t2) > cc, 0L, ifelse(t1 < t2, 1L, 2L))
  d
}

test_that("predict() names the variables that newdata lacks and the levels it does not know", {
  d <- mk()
  fc <- cox(Event(time, st1) ~ g + x, d)
  expect_error(predict(fc, data.frame(g = "a"), times = 1, type = "survival"),
               "newdata does not have the variable(s) of the model: 'x'", fixed = TRUE)
  expect_error(predict(fc, data.frame(g = "c", x = 0), times = 1, type = "survival"), "new level c")
  expect_silent(predict(fc, data.frame(g = "a", x = 0), times = 1, type = "survival"))
  fo <- cox(Event(time, st1) ~ x + offset(0.1 * w), d)
  expect_error(predict(fo, data.frame(x = 0), type = "lp"), "the model has an offset.*'w'")
})

test_that("functions refuse objects they cannot take, with the class and an alternative", {
  d <- mk()
  expect_error(estimates(km(Event(time, st1) ~ 1, d)), "has no table of coefficients")
  expect_error(cif_data(cox(Event(time, st1) ~ x, d)), "an object of class '.*CoxFit' is not one of them")
  expect_error(tt_effect(cox(Event(time, st1) ~ x, d)), "with tt\\(\\) terms")
  expect_error(rmst(1:3, c(1, 0), tau = 2), "time and status differ in length")
  expect_error(rmst(d$time, d$st1, tau = c(1, 2)), "tau must be a single number")
})
