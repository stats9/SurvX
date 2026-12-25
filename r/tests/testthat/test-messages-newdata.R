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

test_that("a column of the data that newdata lacks is not taken from the workspace", {
  d <- mk(); d$g2 <- rep(c("u", "v"), length.out = nrow(d)); two <- data.frame(g = c("a", "b"))
  x <- c(5, -5); w <- c(1, 2); k <- 0.5                        # variables of the same name, as many as rows of newdata
  fits <- list(cox(Event(time, st1) ~ g + x, d), parsurv(Event(time, st1) ~ g + x, d), fg(Event(time, status) ~ g + x, d), csc(Event(time, status) ~ g + x, d),
               csc(Event(time, status) ~ g + x, d, baseline = "weibull"), directcif(Event(time, status) ~ g + x, d), cure(Event(time, st1) ~ g + x, d),
               rforest(Event(time, st1) ~ g + x, d, ntree = 5, seed = 1), parsurv(Event(time, st1) ~ g, d, anc = list(shape = ~ x)), cure(Event(time, st1) ~ g, d, cure = ~ x),
               cox(Event(time, st1) ~ g + offset(x), d), csc(Event(time, status) ~ g, d, cause_offset = list("1" = ~ x)))
  for (f in fits) expect_error(predict(f, two, times = 1), "(lack|does not have|must contain).*\\bx\\b")
  # a constant of the formula is read where the formula was written
  f <- cox(Event(time, st1) ~ I(x - k), d); g <- cox(Event(time, st1) ~ x, d); nd <- data.frame(x = c(0, 1))
  expect_equal(predict(f, nd, times = 1), predict(g, nd, times = 1), tolerance = 1e-10)
  p <- parsurv(Event(time, st1) ~ g, d, anc = list(shape = ~ I(x - k))); expect_equal(dim(predict(p, cbind(two, x = 0), times = 1)), c(2L, 1L))
  expect_equal(dim(predict(cox(Event(time, st1) ~ g + offset(k * x), d), cbind(two, x = 0), times = 1)), c(2L, 1L))
})

test_that("a variable from outside the data has one value for every row of newdata", {
  d <- mk(); z <- d$x; d$x <- NULL
  f <- cox(Event(time, st1) ~ z, d)
  expect_error(suppressWarnings(predict(f, d[1:2, ], times = 1)), "newdata has 2 row(s) but the model 200 value(s)", fixed = TRUE)
  expect_equal(dim(predict(f, d, times = 1)), c(200L, 1L))
  expect_equal(dim(predict(f, data.frame(z = 0:1), times = 1)), c(2L, 1L))
  o <- cox(Event(time, st1) ~ g + offset(z), d)
  expect_error(suppressWarnings(predict(o, d[1:2, ], times = 1)), "must be a column of newdata")
})
