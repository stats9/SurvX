# offset() together with frailty() in cox() (ADR-011, plan R3). survival::coxph(frailty) is a different frailty model, so the
# checks are identities that need no oracle: reparametrisation x*b = x*(b - c) + c*x, the offset-0 case, the boundary.

frailty_offset_data <- function(C = 40, m = 6, seed = 5) {
  set.seed(seed)
  id <- rep(seq_len(C), each = m); z <- rgamma(C, 2, 2)[id]
  x <- rnorm(C * m); o <- rnorm(C * m, 0, 0.3)
  t <- rexp(C * m, 0.1 * z * exp(0.5 * x + o)); cs <- runif(C * m, 0, 15)
  data.frame(time = pmin(t, cs), status = as.integer(t <= cs), x = x, o = o, zero = 0, cx = 0.3 * x, id = id)
}

test_that("cox() frailty: offset 0 is bit-identical", {
  d <- frailty_offset_data()
  a <- cox(Event(time, status) ~ x + frailty(id), d)
  b <- cox(Event(time, status) ~ x + offset(zero) + frailty(id), d)
  expect_identical(coef(a), coef(b)); expect_identical(a@theta, b@theta); expect_identical(a@loglik, b@loglik)
  expect_identical(a@basehaz, b@basehaz)
})

test_that("cox() frailty: an offset c*x moves c out of the coefficient and changes nothing else", {
  d <- frailty_offset_data()
  a <- cox(Event(time, status) ~ x + frailty(id), d)
  b <- cox(Event(time, status) ~ x + offset(cx) + frailty(id), d)
  expect_equal(unname(coef(b)), unname(coef(a)) - 0.3, tolerance = 1e-6)
  expect_equal(b@theta, a@theta, tolerance = 1e-6)
  expect_equal(b@loglik, a@loglik, tolerance = 1e-8)
  nd <- data.frame(x = c(-1, 0.5), cx = 0.3 * c(-1, 0.5), id = 1:2)
  for (fr in c("marginal", "conditional"))
    expect_equal(predict(b, nd, times = c(2, 6), frailty = fr), predict(a, nd, times = c(2, 6), frailty = fr), tolerance = 1e-6)
  expect_error(predict(b, nd[, c("x", "id")], times = 2), "'cx'")                      # P1
})

test_that("cox() frailty: a real offset enters the fit and the prediction", {
  d <- frailty_offset_data()
  a <- cox(Event(time, status) ~ x + offset(o) + frailty(id), d)
  expect_true(is.finite(a@loglik)); expect_true(a@converged)
  p1 <- predict(a, d[1:4, ], times = 5, frailty = "conditional")
  d2 <- d[1:4, ]; d2$o <- d2$o + 1
  p2 <- predict(a, d2, times = 5, frailty = "conditional")
  expect_equal(unname(p2), unname(p1^exp(1)), tolerance = 1e-10)                       # S = exp(-H0 e^(xb+o))
  expect_error(plot(a, which = "survival"), "newdata")
})

test_that("cox() frailty: the boundary fit equals cox() with the offset", {
  set.seed(2); n <- 200; id <- rep(1:40, each = 5)
  d <- data.frame(x = rnorm(n), o = rnorm(n, 0, 0.3), id = id)
  t <- rexp(n, 0.1 * exp(0.5 * d$x + d$o)); cs <- runif(n, 0, 15)
  d$time <- pmin(t, cs); d$status <- as.integer(t <= cs)
  f <- cox(Event(time, status) ~ x + offset(o) + frailty(id), d)
  if (f@boundary) {
    c0 <- cox(Event(time, status) ~ x + offset(o), d, ties = "breslow")
    expect_equal(coef(f), coef(c0), tolerance = 1e-8)
  } else expect_true(f@theta >= 0)
})
