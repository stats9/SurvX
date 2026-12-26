skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# pseudo_glm() (ADR-017): pseudo-observations, estimating equation and sandwich variance against independent computations
skip_if_not_installed("survival")

# independent leave-one-out: survfit on the data without subject i, evaluated at the times
loo_cuminc <- function(d, times, cause = 1L) {
  est <- function(dd) {
    sf <- survival::survfit(survival::Surv(time, factor(status, 0:2)) ~ 1, data = dd)
    k <- which(sf$states == as.character(cause)); p <- sf$pstate[, k]
    vapply(times, function(t) { j <- which(sf$time <= t); if (length(j)) p[max(j)] else 0 }, 0)
  }
  full <- est(d); n <- nrow(d)
  th <- t(vapply(seq_len(n), function(i) n * full - (n - 1) * est(d[-i, ]), full))
  list(full = full, theta = th)
}

test_that("pseudo-observations equal the brute-force jackknife of survfit (cuminc, survival, with ties)", {
  d <- sim_cr(60, seed = 4); d$time <- round(d$time, 1) + 0.1             # ties
  tm <- c(0.5, 1.5)
  fit <- pseudo_glm(Event(time, status) ~ x, d, times = tm)
  ref <- loo_cuminc(d, tm)
  expect_equal(unname(fit@theta), unname(ref$theta), tolerance = 1e-12)
  expect_equal(unname(fit@estimate), ref$full, tolerance = 1e-12)
  fs <- pseudo_glm(Event(time, status) ~ x, d, times = tm, type = "survival", cause = 1)
  expect_equal(unname(fs@theta[, 1]), vapply(seq_len(nrow(d)), function(i) {
    n <- nrow(d); s <- function(dd) { sf <- survival::survfit(survival::Surv(time, status > 0) ~ 1, data = dd)
      sf$surv[max(which(sf$time <= tm[1]))] }
    n * s(d) - (n - 1) * s(d[-i, ]) }, 0), tolerance = 1e-12)
})

test_that("restricted means are the integrals of the step functions", {
  d <- sim_cr(80, seed = 6); tau <- 2
  f <- pseudo_glm(Event(time, status) ~ x, d, times = tau, type = "rmst")
  sf <- survival::survfit(survival::Surv(time, status > 0) ~ 1, data = d)
  tt <- c(0, sf$time[sf$time < tau], tau); ss <- c(1, sf$surv[sf$time < tau])
  expect_equal(unname(f@estimate), sum(ss * diff(tt)), tolerance = 1e-12)
  l <- pseudo_glm(Event(time, status) ~ x, d, times = tau, type = "rmtl")
  r <- pseudo_glm(Event(time, status) ~ x, d, times = tau, type = "rmst")
  # restricted mean time lost to any cause = tau - rmst; with two causes the two rmtl add to it
  l2 <- pseudo_glm(Event(time, status) ~ x, d, times = tau, type = "rmtl", cause = 2)
  expect_equal(unname(l@estimate + l2@estimate), tau - unname(r@estimate), tolerance = 1e-12)
})

test_that("the fit solves the estimating equation and the variance is the clustered sandwich (HC0)", {
  d <- sim_cr(150, seed = 8); tm <- c(0.7, 1.6)
  for (lk in c("identity", "log", "cloglog", "logit")) {
    fit <- pseudo_glm(Event(time, status) ~ x + z, d, times = tm, link = lk)
    X <- fit@X; y <- as.vector(t(fit@theta)); b <- fit@coefficients
    e <- as.vector(X %*% b)
    m <- switch(lk, identity = e, log = exp(e), cloglog = 1 - exp(-exp(e)), logit = plogis(e))
    dm <- switch(lk, identity = 1, log = m, cloglog = exp(e - exp(e)), logit = m * (1 - m))
    U <- X * (dm * (y - m))
    expect_lt(max(abs(colSums(U))), 1e-9)
    A <- solve(crossprod(X * dm))
    id <- rep(seq_len(nrow(d)), each = length(tm))
    S <- rowsum(U, id)
    expect_equal(unname(fit@vcov), unname(A %*% crossprod(S) %*% A), tolerance = 1e-10, info = lk)
  }
})

test_that("pseudo_glm() prediction, cluster, weights, offset and refusals", {
  d <- sim_cr(120, seed = 9); tm <- c(1, 2)
  f <- pseudo_glm(Event(time, status) ~ x + z, d, times = tm, link = "cloglog")
  p <- predict(f, d[1:4, ])
  expect_equal(dim(p), c(4L, 2L)); expect_true(all(p > 0 & p < 1))
  e <- predict(f, d[1:4, ], type = "lp")
  expect_equal(unname(p), unname(1 - exp(-exp(e))), tolerance = 1e-12)
  expect_error(predict(f, d[1:2, ], times = 5), "times must be among")
  # one value with weights 1 is the unweighted fit; weights change the fit
  expect_equal(coef(pseudo_glm(Event(time, status) ~ x, d, times = 1, weights = rep(1, nrow(d)))),
               coef(pseudo_glm(Event(time, status) ~ x, d, times = 1)), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(coef(pseudo_glm(Event(time, status) ~ x, d, times = 1, weights = d$z + 1.5)),
                                coef(pseudo_glm(Event(time, status) ~ x, d, times = 1)))))
  # cluster() changes the variance only
  d$cl <- rep(seq_len(60), 2)
  fc <- pseudo_glm(Event(time, status) ~ x + cluster(cl), d, times = 1)
  f1 <- pseudo_glm(Event(time, status) ~ x, d, times = 1)
  expect_equal(coef(fc), coef(f1), tolerance = 1e-12); expect_false(isTRUE(all.equal(vcov(fc), vcov(f1))))
  # offset
  fo <- pseudo_glm(Event(time, status) ~ x + offset(z), d, times = 1, link = "log")
  expect_equal(as.vector(predict(fo, d[1:3, ], type = "lp")), unname(drop(cbind(1, d$x[1:3]) %*% coef(fo)) + d$z[1:3]), tolerance = 1e-12)
  expect_error(pseudo_glm(Event(time, status) ~ x, d, times = 1, type = "rmst", link = "logit"), "needs a measure in")
  expect_error(pseudo_glm(Event(time, status) ~ x, d, times = c(-1, 2)), "non-negative")
  expect_error(pseudo_glm(Event(time, status) ~ x + strata(cl), d, times = 1), "strata")
  expect_error(pseudo_glm(Event(time, status, entry = time / 10) ~ x, d, times = 1), "delayed entry")
})

test_that("the corrected variance runs with ties, several times, clusters, weights, offsets and every measure", {
  d <- sim_cr(100, seed = 14); d$time <- pmax(round(d$time, 1), 0.1); d$cl <- rep(1:50, 2)
  for (ty in c("cuminc", "survival", "rmst", "rmtl")) {
    f <- pseudo_glm(Event(time, status) ~ x + z, d, times = c(0.8, 1.6), type = ty, variance = "corrected")
    expect_true(all(is.finite(f@vcov)) && all(diag(f@vcov) > 0), info = ty)
    expect_lt(max(abs(diag(f@vcov) / diag(f@vcov_robust) - 1)), 0.3, label = ty)
  }
  f1 <- pseudo_glm(Event(time, status) ~ x + cluster(cl), d, times = 1, variance = "corrected")
  f2 <- pseudo_glm(Event(time, status) ~ x, d, times = 1, variance = "corrected")
  expect_false(isTRUE(all.equal(f1@vcov, f2@vcov)))
  fw <- pseudo_glm(Event(time, status) ~ x, d, times = 1, variance = "corrected", weights = rep(1, nrow(d)))
  expect_equal(unname(fw@vcov), unname(f2@vcov), tolerance = 1e-12)
  expect_no_error(pseudo_glm(Event(time, status) ~ x + offset(z), d, times = 1, link = "log", variance = "corrected"))
  expect_match(paste(utils::capture.output(print(f2)), collapse = "\n"), "corrected plug-in variance")
})

test_that("a covariate far from 0, on another scale or nearly collinear gives the same model, with one and several times", {
  d <- sim_cr(150, seed = 8); set.seed(2); d$u <- rnorm(150)
  for (lk in c("identity", "log", "cloglog", "logit")) for (tm in list(1, c(0.5, 1, 1.5))) for (v in c("robust", "corrected")) {
    fit <- function(q) pseudo_glm(Event(time, status) ~ x + u, q, times = tm, link = lk, variance = v)
    f <- fit(d); b <- length(tm) + 1L
    for (k in list(c(1, 1e3), c(1, 1e6), c(1e8, 0), c(1e-8, 0))) {
      g <- fit(transform(d, x = k[1] * x + k[2]))
      expect_true(g@converged)
      expect_equal(unname(coef(g))[b] * k[1], unname(coef(f))[b], tolerance = 1e-7)
      expect_equal(unname(sqrt(diag(vcov(g))))[b] * k[1], unname(sqrt(diag(vcov(f))))[b], tolerance = 1e-7)
      expect_equal(unname(predict(g)), unname(predict(f)), tolerance = 1e-7)
    }
  }
  near <- pseudo_glm(Event(time, status) ~ x + v, transform(d, v = x + 1e-5 * u), times = c(0.5, 1))
  apart <- pseudo_glm(Event(time, status) ~ x + u, d, times = c(0.5, 1))
  expect_true(near@converged)
  expect_equal(unname(predict(near)), unname(predict(apart)), tolerance = 1e-7)
})

test_that("pseudo-observations equal the definition for every measure, with ties, a time before the first and after the last event", {
  d <- sim_cr(40, seed = 9); d$time <- ceiling(4 * d$time) / 4; tm <- c(0.1, 0.5, 1.1, 50)
  for (type in c("cuminc", "survival", "rmst", "rmtl")) {
    est <- function(q) .pseudo_obs_core(q$time, q$status, 2L, 1L, type, tm)$est
    full <- est(d); th <- .pseudo_obs_core(d$time, d$status, 2L, 1L, type, tm)$theta
    ref <- t(vapply(seq_len(40), function(i) 40 * full - 39 * est(d[-i, ]), full))
    expect_equal(unname(th), unname(ref), tolerance = 1e-10)
  }
})

test_that("pseudo_glm() refuses a time without events, a broken cause and max_iter = 0", {
  d <- sim_cr(80, seed = 4)
  f <- function(...) pseudo_glm(Event(time, status) ~ x, d, ...)
  expect_error(f(times = 1e-6), "no event of cause 1 up to time 1e-06")
  expect_error(f(times = 1e-6, type = "rmst"), "no event up to time 1e-06")
  expect_error(f(times = 1, cause = 7), "no event of cause 7 up to time 1")
  expect_error(f(times = 1, cause = 2.5), "cause must be a whole number")
  expect_error(f(times = 1, max_iter = 0), "max_iter must be a whole number, 1 or larger")
})

test_that("a model without covariates is printed, and its estimates are those of the sample", {
  d <- sim_cr(80, seed = 4)
  for (l in c("identity", "log")) {
    f <- pseudo_glm(Event(time, status) ~ 1, d, times = c(1, 2), link = l)
    expect_output(print(f), "No covariates: the estimates are given by")
    expect_output(print(summary(f)), "No covariates")
    expect_equal(unname(predict(f)[1, ]), unname(f@estimate), tolerance = 1e-9)
  }
  expect_output(print(cifreg_binom(Event(time, status) ~ 1, d, time = 1)), "No covariates")
})

test_that("few events and an extreme covariate value converge (Newton steps near the solution)", {
  set.seed(3); n <- 300; x <- rnorm(n); a <- rexp(n, 0.12 * exp(0.5 * x)); b <- rexp(n, 0.07); cc <- runif(n, 1, 15); t <- pmin(a, b, cc)
  d <- data.frame(time = t, status = ifelse(t == cc, 0L, ifelse(t == a, 1L, 2L)), x = x, g = rep(0:1, n / 2))
  few <- transform(d, status = ifelse(status == 1 & cumsum(status == 1) > 12, 2L, status)); wild <- transform(d, x = replace(x, 7, 100))
  for (dd in list(few, wild)) for (l in c("log", "cloglog", "logit")) {
    f <- pseudo_glm(Event(time, status) ~ x + g, dd, times = 2, link = l)
    expect_true(f@converged, info = l)
    X <- cbind(1, dd$x, dd$g); eta <- drop(X %*% unname(coef(f))); y <- f@theta[, 1]
    mu <- switch(l, log = exp(eta), cloglog = -expm1(-exp(eta)), logit = plogis(eta)); dmu <- switch(l, log = mu, cloglog = exp(eta - exp(eta)), logit = mu * (1 - mu))
    expect_lt(max(abs(colSums(X * dmu * (y - mu)))) / max(abs(X)), 1e-9)
  }
})
