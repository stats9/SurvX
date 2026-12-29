# Derivatives of the generalized gamma likelihood, new data for anc, and messages corrected in version 1.0.1

gg_data <- function(n = 300) {
  set.seed(41); x <- stats::rnorm(n); t <- 4 * exp(0.3 * x) * stats::rweibull(n, 1.4); cc <- stats::runif(n, 1, 9)
  data.frame(time = pmin(t, cc), status = as.integer(t <= cc), x = x, g = rep(c("a", "b"), n / 2), id = rep(seq_len(n / 6), each = 6))
}

test_that("the variance of the generalized gamma model is the inverse curvature of its log-likelihood", {
  d <- gg_data(); f <- parsurv(Event(time, status) ~ x, d, baseline = "gengamma"); th <- unname(coef(f))
  ll <- function(b) {                                       # Prentice (1974), through the gamma distribution of R
    s <- exp(b[3L]); Q <- b[4L]; k <- 1 / Q^2; z <- k * exp(Q * (log(d$time) - b[1L] - b[2L] * d$x) / s)
    sum(ifelse(d$status == 1L, stats::dgamma(z, k, log = TRUE) + log(z) + log(abs(Q) / s / d$time), stats::pgamma(z, k, lower.tail = Q < 0, log.p = TRUE)))
  }
  expect_equal(f@loglik, ll(th), tolerance = 1e-10)
  h <- 2e-3; H <- matrix(0, 4L, 4L); e <- diag(4L) * h
  for (i in 1:4) for (j in 1:4) H[i, j] <- (ll(th + e[i, ] + e[j, ]) - ll(th + e[i, ] - e[j, ]) - ll(th - e[i, ] + e[j, ]) + ll(th - e[i, ] - e[j, ])) / (4 * h^2)
  expect_equal(unname(vcov(f)), solve(-H), tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("covariates of anc keep their bases and types for new data", {
  d <- gg_data(); f <- parsurv(Event(time, status) ~ x, d, anc = list(shape = ~ poly(x, 2)))
  expect_equal(predict(f, d[1:4, ], times = 2), predict(f, times = 2)[1:4, , drop = FALSE], ignore_attr = TRUE)
  f <- parsurv(Event(time, status) ~ g, d, anc = list(shape = ~ x))
  expect_error(predict(f, data.frame(g = "a", x = "one"), times = 2), "'x' was numeric when the model was fitted")
})

test_that("anova() refuses baselines and shape covariates that are not nested; no events stop with their message", {
  d <- gg_data()
  expect_error(anova(parsurv(Event(time, status) ~ x, d, anc = list(shape = ~ x)), parsurv(Event(time, status) ~ x + g, d)), "missing from the larger model")
  expect_error(anova(parsurv(Event(time, status) ~ x + frailty(id), d), parsurv(Event(time, status) ~ x + g + frailty(id), d, baseline = "gompertz")), "not a special case")
  d$status <- 0L
  expect_error(parsurv(Event(time, status) ~ x, d, baseline = "pwexp"), "no events")
})

test_that("generalized gamma with a large |Q|: the fit converges at the maximum and the survival function holds at very small times", {
  set.seed(1); n <- 200; t0 <- 10 * stats::runif(n)^2; cc <- ifelse(stats::runif(n) < 0.3, stats::runif(n) * 10, 9.99)      # long left tail on the log scale
  d <- data.frame(time = pmin(t0, cc), status = as.integer(t0 <= cc))
  f <- parsurv(Event(time, status) ~ 1, d, baseline = "gengamma"); th <- unname(coef(f))
  ll <- function(b) { s <- exp(b[2L]); Q <- b[3L]; k <- 1 / Q^2; z <- k * exp(Q * (log(d$time) - b[1L]) / s)
    sum(ifelse(d$status == 1L, stats::dgamma(z, k, log = TRUE) + log(z) + log(abs(Q) / s / d$time), stats::pgamma(z, k, lower.tail = Q < 0, log.p = TRUE))) }
  expect_true(f@converged); expect_equal(f@loglik, ll(th), tolerance = 1e-10)
  for (j in 1:3) { h <- replace(numeric(3), j, 1e-4); expect_lt(abs(ll(th + h) - ll(th - h)) / 2e-4, 1e-3) }      # the gradient is zero at the estimate
  # cumulative hazard far in the lower tail, against P(a, x) = x^a / Gamma(a + 1) for x that underflows
  fake <- f; fake@coefficients[] <- c(3.4, 2.29, 29.8); s <- exp(2.29); a <- 1 / 29.8^2; t0 <- 1e-200
  want <- 1 - exp(a * (log(a) + 29.8 * (log(t0) - 3.4) / s) - lgamma(a + 1))
  expect_equal(as.numeric(predict(fake, d[1L, ], times = t0)), want, tolerance = 1e-12)
})

test_that("intervals in the far lower tail enter the likelihood of log-normal and generalized gamma models with all their digits", {
  # log{S(L) - S(R)} when both survival probabilities are 1 up to rounding: from the lower tail of the normal distribution instead
  lo <- c(0.001, 0.002, 1, 2, 3, 1.5, 4, 2.5, 0.0005, 6); up <- lo * c(1.5, 2, 1.4, 2, 1.8, 3, 1.3, Inf, 1.2, Inf)
  d <- data.frame(lo = rep(lo, 6), up = rep(up, 6), x = rep(c(0, 1, 0.5), 20))
  ll <- function(p) with(d, { a <- (log(lo) - p[1] - p[2] * x) / exp(p[3]); b <- (log(up) - p[1] - p[2] * x) / exp(p[3])
    low <- a < 0; h <- ifelse(low, pnorm(b, log.p = TRUE), pnorm(a, lower.tail = FALSE, log.p = TRUE)); l <- ifelse(low, pnorm(a, log.p = TRUE), pnorm(b, lower.tail = FALSE, log.p = TRUE))
    sum(h + log1p(-exp(l - h))) })
  f <- parsurv(Interval(lo, up) ~ x, d, baseline = "lognormal")
  expect_true(f@converged)
  expect_equal(as.numeric(logLik(f)), ll(unname(coef(f))), tolerance = 1e-10)
  best <- stats::optim(unname(coef(f)), function(p) -ll(p), control = list(reltol = 1e-14, maxit = 2000))
  expect_equal(-best$value, as.numeric(logLik(f)), tolerance = 1e-9)
  # one subject, 20 standard deviations below the mean: the log-likelihood at fixed parameters through the hazard at early times
  g <- parsurv(Interval(lo, up) ~ 1, transform(d[d$lo >= 1, ], lo = lo, up = up), baseline = "lognormal")
  t0 <- exp(coef(g)[[1]] - 12 * exp(coef(g)[[2]]))
  expect_equal(unname(unlist(predict(g, times = t0, type = "cumhaz")))[1], pnorm(-12), tolerance = 1e-10)
})

test_that("a sample in which the tail integrals are shared by the subjects has the likelihood of pgamma() and its derivatives", {
  set.seed(4); n <- 300
  x <- rnorm(n); t <- exp(1 + 0.3 * x + 0.6 * log(rgamma(n, 2) / 2)); c <- runif(n, 1, 7)
  d <- data.frame(time = pmin(t, c), status = as.integer(t <= c), x = x)
  d$entry <- d$time * runif(n, 0, 0.5)
  lS <- function(w, Q) pgamma(exp(Q * w) / Q^2, 1 / Q^2, lower.tail = Q < 0, log.p = TRUE)
  lf <- function(w, Q) log(abs(Q)) + dgamma(exp(Q * w) / Q^2, 1 / Q^2, log = TRUE) + Q * w - log(Q^2)
  ll <- function(b, cured = 0) {
    w <- function(t) (log(t) - b[1] - b[2] * d$x) / exp(b[3])
    S <- function(t) log(cured + (1 - cured) * exp(lS(w(t), b[4])))
    sum(ifelse(d$status == 1, log1p(-cured) + lf(w(d$time), b[4]) - b[3] - log(d$time), S(d$time)) - S(d$entry))
  }
  f <- parsurv(Event(time, status, entry) ~ x, d, baseline = "gengamma")
  expect_equal(as.numeric(logLik(f)), ll(unname(coef(f))), tolerance = 1e-10)
  expect_equal(unname(solve(-optimHess(coef(f), ll, control = list(ndeps = rep(1e-4, 4))))), unname(vcov(f)), tolerance = 1e-4)
  g <- cure(Event(time, status, entry) ~ x, d, baseline = "gengamma", cure = ~ 1)
  b <- unname(coef(g))
  expect_equal(as.numeric(logLik(g)), ll(b[1:4], plogis(b[5])), tolerance = 1e-10)
})
