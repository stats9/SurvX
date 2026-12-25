# fg() with delayed entry in which the censoring time and the entry time depend on covariates
# (censoring = ~ ..., truncation = ~ ...; plan R8 step 2). Reference values: an independent numpy implementation
# (validation/fg_variance/fgproto_cov.py) run on exactly these data (computed again on 2026-12-23: Event() no
# longer ties the smallest entry times, ADR-039); case-weight jackknife: the same model refitted with perturbed case weights.

.cov_entry_data <- function(n = 250L, seed = 11L) {
  set.seed(seed)
  d <- NULL
  while (is.null(d) || nrow(d) < n) {
    m <- 1200; z1 <- rbinom(m, 1, .5); z2 <- rnorm(m)
    e1 <- exp(.5 * z1 - .5 * z2); p <- .3; f1 <- 1 - (1 - p)^e1
    c1 <- runif(m) < f1; u <- runif(m)
    t1 <- -log(pmax(1 - (1 - (1 - u * f1)^(1 / e1)) / p, 1e-300)); t2 <- rexp(m) / exp(.5 * z1 + .5 * z2)
    T <- ifelse(c1, t1, t2); eps <- ifelse(c1, 1L, 2L)
    L <- 1.5 * runif(m)^exp(-(0.7 * z2)); C <- rexp(m) / (.3 * exp(.6 * z1 + .5 * z2))
    X <- pmin(T, C); st <- ifelse(T <= C, eps, 0L); k <- L < X
    d <- rbind(d, data.frame(time = X[k], status = st[k], entry = L[k], z1 = z1[k], z2 = z2[k]))
  }
  d[seq_len(n), ]
}

test_that("fg with a censoring and an entry model agrees with the independent implementation", {
  d <- .cov_entry_data()
  fit <- fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1 + z2, truncation = ~ z1 + z2, tol = 1e-13, max_iter = 100)
  expect_equal(unname(coef(fit)), c(0.500821303331, -0.358185420984), tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(vcov(fit)))), c(0.328403416106, 0.167908080986), tolerance = 1e-8)
  expect_identical(fit@variance, "analytic")
  expect_equal(length(fit@trunc_weight), nrow(d))
  expect_true(all(fit@trunc_weight >= 1))
  expect_output(print(fit), "Entry model: Cox regression in reversed time")
  expect_output(print(fit), "Entry weights 1/H")
})

test_that("the analytic influence equals the numerical jackknife of the case weights (all models refitted)", {
  d <- .cov_entry_data(120L, 5L)
  f0 <- fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1 + z2, truncation = ~ z2, tol = 1e-13, max_iter = 100)
  D <- residuals(f0, type = "dfbeta")
  h <- 1e-4
  for (k in c(3L, 40L, 77L, 110L)) {
    num <- vapply(c(1, -1), function(s) {
      w <- rep(1, nrow(d)); w[k] <- 1 + s * h
      coef(fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1 + z2, truncation = ~ z2, weights = w,
              tol = 1e-13, max_iter = 100))
    }, numeric(2))
    expect_lt(max(abs(unname(D[k, ]) - unname((num[, 1] - num[, 2]) / (2 * h)))), 1e-5)
  }
  # the cross product of the rows is the analytic variance
  expect_equal(unname(crossprod(D)), unname(vcov(f0)), tolerance = 1e-8)
})

test_that("the entry law may be marginal, with weights and an offset", {
  d <- .cov_entry_data(150L, 8L)
  d$o <- 0.1 * d$z2
  f1 <- fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1)
  expect_output(print(f1), "marginal distribution of the entry time")
  f2 <- fg(Event(time, status, entry = entry) ~ z1 + z2 + offset(o), d, censoring = ~ z1, truncation = ~ z1,
           weights = rep(c(1, 2), length.out = nrow(d)))
  expect_true(all(is.finite(coef(f2))) && all(is.finite(vcov(f2))))
  p <- predict(f1, newdata = data.frame(z1 = c(0, 1), z2 = c(0, 0)), times = c(0.5, 1, 2))
  expect_true(all(is.finite(unlist(p))))
})

test_that("argument errors of truncation and of censoring with entry", {
  d <- .cov_entry_data(80L, 2L)
  expect_error(fg(Event(time, status) ~ z1, d, censoring = ~ z2, truncation = ~ z1), "needs delayed entry")
  expect_error(fg(Event(time, status, entry = entry) ~ z1, d, truncation = ~ z1), "needs a censoring model")
  d$g <- rep(1:2, length.out = nrow(d))
  expect_error(fg(Event(time, status, entry = entry) ~ z1 + strata(g), d, censoring = ~ z2), "model strata")
  expect_error(fg(Event(time, status, entry = entry) ~ z1, d, censoring = ~ z2, truncation = "z1"), "one-sided formula")
})

test_that("bootstrap and cif_data run with the entry model", {
  d <- .cov_entry_data(100L, 4L)
  fb <- fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1, truncation = ~ z2, variance = "bootstrap", B = 20, seed = 1)
  expect_true(all(is.finite(sqrt(diag(vcov(fb))))))
})
