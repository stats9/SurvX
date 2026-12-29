# rmtl(): area under the Aalen-Johansen cumulative incidence, its variance (numerical derivative oracle), contrasts.
library(survival)

.rm_data <- function(n = 200, entry = FALSE, ties = FALSE, seed = 3) {
  set.seed(seed)
  t1 <- rexp(n, 0.1); t2 <- rexp(n, 0.06); cens <- runif(n, 2, 12)
  tm <- pmin(t1, t2, cens); st <- ifelse(tm == cens, 0L, ifelse(t1 < t2, 1L, 2L))
  if (ties) tm <- round(tm, 1) + 0.1
  d <- data.frame(time = tm, status = st, g = sample(c("a", "b", "c"), n, TRUE))
  if (entry) { d$entry <- runif(n, 0, 2); d <- d[d$time > d$entry, ] }
  d
}

# plain-R reference: numerical gradient of the area with respect to the hazard increments, Greenwood covariance
.rm_numvar <- function(time, status, K, k, tau, aalen = FALSE) {
  area <- function(dL, t) { S <- 1; F <- 0; Fv <- numeric(length(t))
    for (j in seq_along(t)) { F <- F + S * dL[j, k]; Fv[j] <- F; S <- S * (1 - sum(dL[j, ])) }
    sum(Fv * diff(c(t, tau))) }
  ev <- sort(unique(time[status > 0 & time <= tau]))
  Y <- sapply(ev, function(u) sum(time >= u))
  d <- sapply(seq_len(K), function(l) sapply(ev, function(u) sum(time == u & status == l)))
  dL <- d / Y; v <- 0
  for (j in seq_along(ev)) {
    g <- sapply(seq_len(K), function(l) { h <- 1e-6; up <- dn <- dL; up[j, l] <- up[j, l] + h; dn[j, l] <- dn[j, l] - h
      (area(up, ev) - area(dn, ev)) / (2 * h) })
    C <- if (aalen) diag(d[j, ] / Y[j]^2, K) else { C <- -outer(d[j, ], d[j, ]) / Y[j]^3; diag(C) <- d[j, ] * (Y[j] - d[j, ]) / Y[j]^3; C }
    v <- v + drop(t(g) %*% C %*% g)
  }
  c(mean = area(dL, ev), se = sqrt(v))
}

test_that("rmtl: area and standard error equal the numerical-derivative reference (no entry, ties)", {
  for (ties in c(FALSE, TRUE)) {
    d <- .rm_data(120, ties = ties)
    for (tau in c(3, 7)) for (k in 1:2) {
      ref <- .rm_numvar(d$time, d$status, 2, k, tau)
      f <- rmtl(Event(time, status) ~ 1, d, tau = tau, cause = k)
      expect_equal(f@estimates$rmtl, unname(ref["mean"]), tolerance = 1e-12)
      expect_equal(f@estimates$se, unname(ref["se"]), tolerance = 1e-7)
      fa <- rmtl(Event(time, status) ~ 1, d, tau = tau, cause = k, variance = "aalen")
      expect_equal(fa@estimates$se, unname(.rm_numvar(d$time, d$status, 2, k, tau, aalen = TRUE)["se"]), tolerance = 1e-7)
    }
  }
})

test_that("rmtl: area equals the survfit restricted mean in the state, also with delayed entry", {
  for (en in c(FALSE, TRUE)) {
    d <- .rm_data(200, entry = en)
    s <- if (en) survfit(Surv(entry, time, factor(status)) ~ 1, data = d, id = seq_len(nrow(d))) else survfit(Surv(time, factor(status)) ~ 1, data = d)
    for (tau in c(4, 9)) for (k in 1:2) {
      f <- if (en) Event(time, status, entry = entry) ~ 1 else Event(time, status) ~ 1
      r <- rmtl(f, d, tau = tau, cause = k)
      expect_equal(r@estimates$rmtl, summary(s, rmean = tau)$table[as.character(k), "rmean"], tolerance = 1e-10)
    }
  }
})

test_that("rmtl: identities (time lost to all causes plus RMST equals tau; ij equals greenwood without entry)", {
  d <- .rm_data(150)
  tau <- 6
  tot <- rmtl(Event(time, status) ~ 1, d, tau = tau, cause = 1)@estimates$rmtl + rmtl(Event(time, status) ~ 1, d, tau = tau, cause = 2)@estimates$rmtl
  expect_equal(tot + rmst(d$time, as.integer(d$status > 0), tau)[["rmst"]], tau, tolerance = 1e-12)
  a <- rmtl(Event(time, status) ~ 1, d, tau = c(2, 6), cause = 1); b <- rmtl(Event(time, status) ~ 1, d, tau = c(2, 6), cause = 1, variance = "ij")
  expect_equal(a@estimates$se, b@estimates$se, tolerance = 1e-12)
  de <- .rm_data(150, entry = TRUE)
  g <- rmtl(Event(time, status, entry = entry) ~ 1, de, tau = 6); j <- rmtl(Event(time, status, entry = entry) ~ 1, de, tau = 6, variance = "ij")
  expect_true(all(is.finite(c(g@estimates$se, j@estimates$se))))
  expect_lt(abs(g@estimates$se / j@estimates$se - 1), 0.1)
})

test_that("rmtl: groups, contrasts and the Wald test", {
  d <- .rm_data(300)
  f <- rmtl(Event(time, status) ~ g, d, tau = c(3, 6), cause = 1)
  e <- f@estimates; k <- f@contrasts
  expect_equal(nrow(e), 6L); expect_equal(nrow(k), 4L)
  i <- k$group == "b" & k$tau == 6
  m1 <- e$rmtl[e$group == "b" & e$tau == 6]; m0 <- e$rmtl[e$group == "a" & e$tau == 6]
  s1 <- e$se[e$group == "b" & e$tau == 6]; s0 <- e$se[e$group == "a" & e$tau == 6]
  expect_equal(k$difference[i], m1 - m0, tolerance = 1e-12)
  expect_equal(k$se_difference[i], sqrt(s1^2 + s0^2), tolerance = 1e-12)
  expect_equal(k$ratio[i], m1 / m0, tolerance = 1e-12)
  expect_equal(k$p_difference[i], 2 * pnorm(-abs((m1 - m0) / sqrt(s1^2 + s0^2))), tolerance = 1e-9)
  expect_equal(k$lower_ratio[i], exp(log(m1 / m0) - qnorm(0.975) * sqrt((s1 / m1)^2 + (s0 / m0)^2)), tolerance = 1e-9)
  d2 <- d[d$g != "c", ]
  tt <- rmtl_test(Event(time, status) ~ g, d2, tau = 6)
  f2 <- rmtl(Event(time, status) ~ g, d2, tau = 6)
  expect_equal(tt$difference, f2@contrasts$difference, tolerance = 1e-12)
  expect_equal(tt$p.value, f2@contrasts$p_difference, tolerance = 1e-12)
  expect_error(rmtl_test(Event(time, status) ~ g, d, tau = 6), "exactly two groups")
})

test_that("rmtl: argument errors, delayed entry warning, generics, printing", {
  d <- .rm_data(100)
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = -1), "positive")
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = 5, cause = 3), "does not occur")
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = 5, cause = 0), "whole number")
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = 5, level = 2), "level")
  f <- rmtl(Event(time, status) ~ g, d, tau = 5)
  expect_s3_class(as.data.frame(f), "data.frame")
  expect_error(coef(f), "not defined")
  expect_error(predict(f), "not defined")
  expect_output(print(f), "Restricted mean time lost")
  expect_s3_class(summary(f), "SurvX::FitSummary")
  dd <- d; dd$entry <- pmax(dd$time - 0.01, 0) * 0.999
  expect_warning(rmtl(Event(time, status, entry = entry) ~ 1, dd[dd$entry < dd$time, ], tau = 5), "at risk at the first event time")
})

# covariance of the areas between horizons: plain-R numerical gradients, Greenwood (or Aalen) covariance of the increments
.rm_numcov <- function(time, status, K, k, taus, aalen = FALSE) {
  ev <- sort(unique(time[status > 0 & time <= max(taus)]))
  Y <- sapply(ev, function(u) sum(time >= u))
  d <- sapply(seq_len(K), function(l) sapply(ev, function(u) sum(time == u & status == l)))
  dL <- d / Y
  area <- function(dL, tau) { e <- which(ev <= tau); S <- 1; F <- 0; Fv <- numeric(length(e))
    for (j in e) { F <- F + S * dL[j, k]; Fv[j] <- F; S <- S * (1 - sum(dL[j, ])) }
    sum(Fv * diff(c(ev[e], tau))) }
  grad <- lapply(taus, function(tau) { g <- matrix(0, length(ev), K)
    for (j in which(ev <= tau)) for (l in seq_len(K)) { h <- 1e-6; up <- dn <- dL; up[j, l] <- up[j, l] + h; dn[j, l] <- dn[j, l] - h
      g[j, l] <- (area(up, tau) - area(dn, tau)) / (2 * h) }
    g })
  V <- matrix(0, length(taus), length(taus))
  for (a in seq_along(taus)) for (b in seq_along(taus)) for (j in seq_along(ev)) {
    C <- if (aalen) diag(d[j, ] / Y[j]^2, K) else { C <- -outer(d[j, ], d[j, ]) / Y[j]^3; diag(C) <- d[j, ] * (Y[j] - d[j, ]) / Y[j]^3; C }
    V[a, b] <- V[a, b] + drop(grad[[a]][j, ] %*% C %*% grad[[b]][j, ])
  }
  V
}

test_that("rmtl: covariance between horizons equals the numerical-derivative reference; diagonal is se^2", {
  d <- .rm_data(100, ties = TRUE)
  taus <- c(2, 5, 8)
  for (k in 1:2) for (aalen in c(FALSE, TRUE)) {
    f <- rmtl(Event(time, status) ~ 1, d, tau = taus, cause = k, variance = if (aalen) "aalen" else "greenwood")
    V <- f@covariance[[1L]]
    expect_equal(unname(V), .rm_numcov(d$time, d$status, 2, k, taus, aalen), tolerance = 1e-6)
    expect_equal(sqrt(diag(V)), f@estimates$se, tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(unname(V), unname(t(V)), tolerance = 1e-14)
  }
  # delayed entry: the jackknife form is symmetric, positive semi-definite, its diagonal the squared standard error
  de <- .rm_data(150, entry = TRUE)
  fe <- rmtl(Event(time, status, entry = entry) ~ 1, de, tau = taus, variance = "ij")
  Ve <- fe@covariance[[1L]]
  expect_equal(sqrt(diag(Ve)), fe@estimates$se, tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(min(eigen(Ve, symmetric = TRUE, only.values = TRUE)$values) > -1e-12)
})

test_that("rmtl: vcov() and the joint test over several horizons", {
  d <- .rm_data(300); d2 <- d[d$g != "c", ]
  f <- rmtl(Event(time, status) ~ g, d, tau = c(3, 6), cause = 1)
  V <- vcov(f)
  expect_equal(dim(V), c(6L, 6L))
  expect_equal(sqrt(diag(V)), f@estimates$se, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(V[1, 5], 0); expect_gt(V[1, 4], 0)                                   # different groups are independent
  tt <- rmtl_test(Event(time, status) ~ g, d2, tau = c(3, 6))
  f2 <- rmtl(Event(time, status) ~ g, d2, tau = c(3, 6))
  dif <- f2@contrasts$difference
  cv <- f2@covariance$a + f2@covariance$b
  chi <- drop(t(dif) %*% solve(cv) %*% dif)
  expect_equal(tt$statistic, chi, tolerance = 1e-9)
  expect_equal(tt$df, 2L)
  expect_equal(tt$p.value, pchisq(chi, 2, lower.tail = FALSE), tolerance = 1e-9)
  expect_equal(nrow(tt$by_tau), 2L)
  # one horizon: the joint test is the square of z
  t1 <- rmtl_test(Event(time, status) ~ g, d2, tau = 6)
  expect_null(t1$by_tau)
})

test_that("rmtl: simultaneous band and max-|z| test", {
  d <- .rm_data(300); d2 <- d[d$g != "c", ]
  f <- rmtl(Event(time, status) ~ 1, d, tau = c(2, 4, 7), band = "simultaneous", B = 20000, seed = 1, rng = "core")
  p <- rmtl(Event(time, status) ~ 1, d, tau = c(2, 4, 7))
  expect_equal(f@band, "simultaneous")
  expect_gt(f@critical[[1]], qnorm(0.975)); expect_lt(f@critical[[1]], qnorm(1 - 0.025 / 3) + 0.05)   # between the pointwise and the Bonferroni value
  expect_true(all(f@estimates$upper - f@estimates$lower > p@estimates$upper - p@estimates$lower))
  expect_equal(f@estimates$rmtl, p@estimates$rmtl)
  f2 <- rmtl(Event(time, status) ~ 1, d, tau = c(2, 4, 7), band = "simultaneous", B = 20000, seed = 1, rng = "core")
  expect_identical(f@critical, f2@critical)                                                              # reproducible
  tt <- rmtl_test(Event(time, status) ~ g, d2, tau = c(2, 5), B = 5000, seed = 2, rng = "core")
  expect_true(tt$max_z$p.value > 0 && tt$max_z$p.value <= 1)
  expect_equal(tt$max_z$statistic, max(abs(tt$by_tau$z)), tolerance = 1e-12)
  expect_equal(tt$max_z$lower, tt$difference - tt$max_z$critical * tt$se, tolerance = 1e-12)
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = c(2, 4), band = "simultaneous", B = 10, seed = 1, rng = "core"), "at least|>= 100")
  expect_error(rmtl(Event(time, status) ~ 1, d, tau = c(1e-6, 2), band = "simultaneous", seed = 1, rng = "core"), "zero or missing")
})

test_that("rmtl: log scale and a band over a fine grid of horizons", {
  d <- .rm_data(300)
  p <- rmtl(Event(time, status) ~ 1, d, tau = c(3, 6), scale = "log")@estimates
  q <- rmtl(Event(time, status) ~ 1, d, tau = c(3, 6))@estimates
  z <- qnorm(0.975)
  expect_equal(p$lower, q$rmtl * exp(-z * q$se / q$rmtl), tolerance = 1e-12)
  expect_equal(p$upper, q$rmtl * exp(z * q$se / q$rmtl), tolerance = 1e-12)
  expect_true(all(p$lower > 0))
  s <- rmtl(Event(time, status) ~ 1, d, tau = c(3, 6), scale = "log", band = "simultaneous", B = 4000, seed = 1, rng = "core")
  cc <- s@critical[[1]]
  expect_equal(s@estimates$upper, q$rmtl * exp(cc * q$se / q$rmtl), tolerance = 1e-12)
  # a fine grid: the correlation matrix is numerically singular (rank far below the grid size) and must still work
  grid <- seq(0.5, 11, length.out = 120)
  g <- rmtl(Event(time, status) ~ 1, d, tau = grid, band = "simultaneous", B = 4000, seed = 1, rng = "core")
  expect_gt(g@critical[[1]], rmtl(Event(time, status) ~ 1, d, tau = c(3, 6), band = "simultaneous", B = 4000, seed = 1, rng = "core")@critical[[1]] - 0.1)
  expect_lt(g@critical[[1]], qnorm(1 - 0.025 / 120))
  expect_equal(nrow(g@estimates), 120L)
  expect_no_error(with_null_device(plot(g)))
})
