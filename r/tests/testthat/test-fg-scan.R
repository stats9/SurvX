# The forward-backward scan of sc_fg_fit without delayed entry (plan R5): weights, strata, offset, censoring groups, clusters.
# Oracles: (A = B) the expanded counting-process fit of the same core function (entry = 0 gives the same weights as no entry),
# the earlier scan of fg() (unit case), and the numerical infinitesimal jackknife of the case weights (all weights, also the
# estimated censoring distribution, re-estimated). Identities: zero weight = removed row, row order, integer weights.

fsc_data <- function(n = 240, seed = 91, ties = FALSE, rate2 = 0.1, crate = NULL, beta2 = 0) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(0:2, n, TRUE), h = sample(0:1, n, TRUE), o = rnorm(n, 0, 0.3),
                  cl = sample(seq_len(n %/% 3), n, TRUE))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, rate2 * exp(-0.4 * d$z + beta2 * d$x)); cs <- if (is.null(crate)) runif(n, 0.5, 9) else rexp(n, crate)
  if (ties) { t1 <- ceiling(t1 * 4) / 4; t2 <- ceiling(t2 * 4) / 4; cs <- ceiling(cs * 4) / 4 }
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 <= t2, 1L, 2L))
  d$wt <- runif(n, 0.5, 2)
  d
}
fsc_X <- function(d) as.matrix(d[c("x", "z")])
fsc_fit <- function(d, entry = NULL, ...) SurvX:::.fg_fit_core(d$time, d$status, fsc_X(d), entry = entry, entry_weights = "geskus",
                                                              max_iter = 100L, tol = 1e-13, ...)

test_that("scan = expanded fit (A = B) with weights, strata, offset, censoring groups, with and without ties", {
  for (ties in c(FALSE, TRUE)) {
    d <- fsc_data(ties = ties)
    d$wt[sample(nrow(d), 15)] <- 0                                   # zero weights are left out
    a <- fsc_fit(d, weights = d$wt, offset = d$o, strata = d$g, group = d$h)                       # the scan
    b <- fsc_fit(d, entry = rep(0, nrow(d)), weights = d$wt, offset = d$o, strata = d$g, group = d$h)   # expanded rows
    cat(sprintf("\n  ties %s: A = B max|diff|: beta %.1e, model variance %.1e, loglik %.1e", ties,
                max(abs(a$coefficients - b$coefficients)), max(abs(a$vcov_model - b$vcov_model)), abs(a$loglik - b$loglik)))
    expect_equal(a$coefficients, b$coefficients, tolerance = 1e-9)
    expect_equal(a$vcov_model, b$vcov_model, tolerance = 1e-8)
    expect_equal(a$loglik, b$loglik, tolerance = 1e-10)
    expect_equal(a$loglik_null, b$loglik_null, tolerance = 1e-10)
    ba <- SurvX:::.fg_fit_baseline(d$time, d$status, fsc_X(d), a$coefficients, weights = d$wt, offset = d$o, strata = d$g, group = d$h)
    bb <- SurvX:::.fg_fit_baseline(d$time, d$status, fsc_X(d), a$coefficients, entry = rep(0, nrow(d)), weights = d$wt, offset = d$o,
                                   strata = d$g, group = d$h, entry_weights = "geskus")
    expect_equal(ba$cumhaz, bb$cumhaz, tolerance = 1e-9)
    expect_equal(ba$time, bb$time)
    expect_equal(ba$strata, bb$strata)
  }
})

test_that("no modifier: the scan of sc_fg_fit equals the scan of fg() (variance with the censoring term included)", {
  d <- fsc_data(ties = TRUE)
  f <- fg(Event(time, status) ~ x + z, d)
  r <- fsc_fit(d)
  expect_equal(unname(r$coefficients), unname(coef(f)), tolerance = 1e-9)
  expect_equal(unname(r$vcov_model), unname(f@vcov_model), tolerance = 1e-8)
  expect_equal(unname(r$vcov_robust), unname(f@vcov_robust), tolerance = 1e-8)      # Fine and Gray (1999) sandwich, as crr
  expect_equal(r$loglik, f@loglik, tolerance = 1e-10)
})

test_that("robust variance: close to the numerical infinitesimal jackknife; the censoring term matters", {
  ij <- function(d, use, eps = 1e-5) {
    n <- nrow(d)
    f <- function(w) fsc_fit(d, entry = rep(0, n), weights = w, offset = if (use$off) d$o, strata = if (use$str) d$g,
                             group = if (use$grp) d$h)$coefficients
    D <- t(vapply(seq_len(n), function(i) {
      wp <- d$wt; wm <- d$wt; wp[i] <- wp[i] * (1 + eps); wm[i] <- wm[i] * (1 - eps)
      (f(wp) - f(wm)) / (2 * eps)
    }, numeric(2)))
    crossprod(rowsum(D, if (use$cl) d$cl else seq_len(n)))
  }
  for (use in list(list(off = FALSE, str = FALSE, grp = FALSE, cl = FALSE), list(off = TRUE, str = TRUE, grp = TRUE, cl = FALSE),
                   list(off = TRUE, str = TRUE, grp = FALSE, cl = TRUE))) {
    d <- fsc_data(n = 100, seed = 5, ties = TRUE, rate2 = 0.4, crate = 0.3, beta2 = 1.5)    # many competing events and heavy censoring
    a <- fsc_fit(d, weights = d$wt, offset = if (use$off) d$o, strata = if (use$str) d$g, group = if (use$grp) d$h,
                 cluster = if (use$cl) d$cl)
    known <- fsc_fit(d, entry = rep(0, nrow(d)), weights = d$wt, offset = if (use$off) d$o, strata = if (use$str) d$g,
                     group = if (use$grp) d$h, cluster = if (use$cl) d$cl)$vcov_robust      # expanded rows: weights treated as known
    V <- ij(d, use)
    e1 <- max(abs(a$vcov_robust - V)) / max(abs(V)); e0 <- max(abs(known - V)) / max(abs(V))
    cat(sprintf("\n  offset %s strata %s groups %s cluster %s: |V1 - IJ| %.1e, |known weights - IJ| %.1e (relative)", use$off, use$str,
                use$grp, use$cl, e1, e0))
    expect_lt(e1, 1e-2)                  # the Fine-Gray form uses the Nelson-Aalen increment, the jackknife the Kaplan-Meier one
    expect_lt(e1, e0 / 3)                # leaving the censoring term out is clearly worse
  }
})

test_that("identities: zero weight = removed row, row order, integer weights = repeated rows, cluster of singletons", {
  d <- fsc_data(n = 150, seed = 17, ties = TRUE)
  w <- d$wt; w[1:20] <- 0
  a <- fsc_fit(d, weights = w, offset = d$o, strata = d$g, group = d$h, cluster = d$cl)
  k <- w > 0
  b <- SurvX:::.fg_fit_core(d$time[k], d$status[k], fsc_X(d)[k, ], weights = w[k], offset = d$o[k], strata = d$g[k], group = d$h[k],
                            cluster = d$cl[k], entry_weights = "geskus", max_iter = 100L, tol = 1e-13)
  expect_equal(a$coefficients, b$coefficients, tolerance = 1e-10)
  expect_equal(a$vcov_robust, b$vcov_robust, tolerance = 1e-9)
  o <- sample(nrow(d))
  p <- SurvX:::.fg_fit_core(d$time[o], d$status[o], fsc_X(d)[o, ], weights = w[o], offset = d$o[o], strata = d$g[o], group = d$h[o],
                            cluster = d$cl[o], entry_weights = "geskus", max_iter = 100L, tol = 1e-13)
  expect_equal(a$coefficients, p$coefficients, tolerance = 1e-10)
  expect_equal(a$vcov_model, p$vcov_model, tolerance = 1e-9)
  expect_equal(a$vcov_robust, p$vcov_robust, tolerance = 1e-9)
  # integer weights: coefficients and model variance as repeated rows
  wi <- sample(1:3, nrow(d), TRUE)
  m1 <- fsc_fit(d, weights = wi, strata = d$g, group = d$h)
  idx <- rep(seq_len(nrow(d)), wi)
  m2 <- SurvX:::.fg_fit_core(d$time[idx], d$status[idx], fsc_X(d)[idx, ], strata = d$g[idx], group = d$h[idx], entry_weights = "geskus",
                             max_iter = 100L, tol = 1e-13)
  expect_equal(m1$coefficients, m2$coefficients, tolerance = 1e-9)
  expect_equal(m1$vcov_model, m2$vcov_model, tolerance = 1e-8)
  # each subject its own cluster = no cluster
  s <- fsc_fit(d, weights = w, cluster = seq_len(nrow(d)))
  expect_equal(s$vcov_robust, fsc_fit(d, weights = w)$vcov_robust, tolerance = 1e-12)
})

test_that("fg() with extras and no delayed entry uses the censoring term in the robust variance", {
  d <- fsc_data(n = 150, seed = 3, ties = TRUE)
  f <- fg(Event(time, status) ~ x + z + strata(g) + offset(o), d, weights = d$wt)
  r <- fsc_fit(d, weights = d$wt, offset = d$o, strata = d$g, group = d$g)
  expect_equal(unname(coef(f)), unname(r$coefficients), tolerance = 1e-9)
  expect_equal(unname(f@vcov_robust), unname(r$vcov_robust), tolerance = 1e-9)
})
