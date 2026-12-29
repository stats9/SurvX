# Analytic variance of fg() with delayed entry (plan R6, fg_ij.hpp): the exact infinitesimal jackknife of the case weights,
# including the estimation of the censoring, entry and all-cause distributions. Oracle: the numerical infinitesimal jackknife
# (central differences of the coefficients when the weight of one subject is multiplied by 1 +- eps; every weight re-estimated).
# Independent prototype: validation/fg_variance/fgproto.py (numpy).

fan_data <- function(n = 90, seed = 12, ties = FALSE) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(0:1, n, TRUE), h = sample(0:1, n, TRUE), o = rnorm(n, 0, 0.3),
                  cl = sample(seq_len(n %/% 3), n, TRUE))
  t1 <- rexp(n, 0.3 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, 0.3 * exp(-0.4 * d$z + 0.5 * d$x)); cs <- runif(n, 1, 6)
  if (ties) { t1 <- ceiling(t1 * 4) / 4; t2 <- ceiling(t2 * 4) / 4; cs <- ceiling(cs * 4) / 4 }
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 <= t2, 1L, 2L))
  d$entry <- ifelse(runif(n) < 0.6, runif(n, 0, 0.8) * d$time, 0)
  if (ties) d$entry <- floor(d$entry * 4) / 4
  d$entry[d$entry >= d$time] <- 0
  d$wt <- runif(n, 0.5, 2)
  d
}
fan_fit <- function(d, kind, analytic = FALSE, w = NULL, use) {
  SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), entry = d$entry, weights = w, offset = if (use$off) d$o,
                       strata = if (use$str) d$g, group = if (use$grp) d$h, cluster = if (use$cl) d$cl, entry_weights = kind,
                       max_iter = 100L, tol = 1e-14, analytic = analytic)
}
fan_ij <- function(d, kind, use, eps = 1e-5) {
  n <- nrow(d); w0 <- if (use$w) d$wt else rep(1, n)
  D <- t(vapply(seq_len(n), function(i) {
    wp <- w0; wm <- w0; wp[i] <- wp[i] * (1 + eps); wm[i] <- wm[i] * (1 - eps)
    (fan_fit(d, kind, w = wp, use = use)$coefficients - fan_fit(d, kind, w = wm, use = use)$coefficients) / (2 * eps)
  }, numeric(2)))
  crossprod(rowsum(D, if (use$cl) d$cl else seq_len(n)))
}

test_that("analytic variance = numerical infinitesimal jackknife (both entry weights, ties, strata, groups, weights, offset, clusters)", {
  cases <- list(list(w = FALSE, off = FALSE, str = FALSE, grp = FALSE, cl = FALSE, ties = FALSE),
                list(w = FALSE, off = FALSE, str = FALSE, grp = FALSE, cl = FALSE, ties = TRUE),
                list(w = TRUE, off = TRUE, str = TRUE, grp = TRUE, cl = FALSE, ties = FALSE),
                list(w = TRUE, off = TRUE, str = TRUE, grp = FALSE, cl = TRUE, ties = TRUE))
  for (kind in c("geskus", "zhang")) for (use in cases) {
    d <- fan_data(ties = use$ties)
    a <- fan_fit(d, kind, analytic = TRUE, w = if (use$w) d$wt, use = use)
    V <- fan_ij(d, kind, use)
    e <- max(abs(a$vcov_analytic - V)) / max(abs(V)); er <- max(abs(a$vcov_robust - V)) / max(abs(V))
    cat(sprintf("\n  %s ties %s w %s off %s strata %s groups %s cluster %s: |analytic - IJ| %.1e, |robust - IJ| %.1e (relative)", kind,
                use$ties, use$w, use$off, use$str, use$grp, use$cl, e, er))
    expect_lt(e, 1e-5)
  }
})

test_that("without entry the analytic variance is the Fine-Gray sandwich (equals robust)", {
  d <- fan_data(); d$entry <- NULL
  r <- SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), weights = d$wt, offset = d$o, strata = d$g, group = d$h, cluster = d$cl,
                            analytic = TRUE)
  expect_equal(r$vcov_analytic, r$vcov_robust, tolerance = 1e-10)
})

test_that("fg(variance = 'analytic') = the core variance; print says so; plain fits equal robust", {
  d <- fan_data(ties = TRUE)
  f <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl) + offset(o), d, variance = "analytic", weights = d$wt,
          entry_weights = "zhang")
  use <- list(w = TRUE, off = TRUE, str = TRUE, grp = TRUE, cl = TRUE)
  a <- SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), entry = d$entry, weights = d$wt, offset = d$o, strata = d$g,
                            group = d$g, cluster = d$cl, entry_weights = "zhang", analytic = TRUE)
  expect_equal(unname(vcov(f)), unname(a$vcov_analytic), tolerance = 1e-10)
  expect_equal(unname(f@vcov_analytic), unname(vcov(f)))
  expect_true(any(grepl("analytic", capture.output(print(f)))))
  d$entry <- NULL
  g <- fg(Event(time, status) ~ x + z, d, variance = "analytic")
  expect_equal(unname(vcov(g)), unname(g@vcov_robust), tolerance = 1e-12)
})

test_that("predict(se = TRUE) at chosen times equals the influence of all event times (sc_cif_coherent)", {
  set.seed(4); n <- 90
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), s = rep(1:2, length.out = n), g = rep(1:3, length.out = n), id = rep(1:45, 2), w = rep(c(1, 0.7, 1.9), length.out = n))
  t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.15); cs <- runif(n, 1, 10)
  d$time <- pmin(t1, t2, cs); d$status <- ifelse(cs == d$time, 0L, ifelse(t1 < t2, 1L, 2L)); d$e <- 0.4 * d$time * rep(0:1, length.out = n)
  N <- data.frame(x = c(-1, 0, 2), z = c(0, 1, 1), s = c(1, 2, 1)); at <- c(6, 0.001, 2, 4, 2)
  A <- Event(time, status) ~ x + z; B <- Event(time, status, entry = e) ~ x + z + strata(s) + cluster(id)
  fits <- list(fg(A, d), fg(Event(time, status, entry = e) ~ x + z, d), fg(B, d, weights = d$w, censoring_strata = ~ g),
               fg(B, d, weights = d$w, censoring_strata = ~ g, entry_weights = "geskus"), fg(A, d, censoring = ~ x, weights = d$w, censoring_strata = ~ g),
               fg(Event(time, status, entry = e) ~ x + z, d, censoring = ~ x, truncation = ~ z))
  for (f in fits) {
    r <- SurvX:::.coherent_fg_call(list(f), N, at, 7, 0L, 0L, -1, 0.95)
    p <- predict(f, N, times = at, se = TRUE)
    expect_equal(as.vector(t(p$se)), r$se, tolerance = 1e-10)
    expect_identical(p$se, predict(f, N, times = at, se = TRUE, threads = 3)$se)
  }
  expect_true(all(predict(fits[[1L]], N, times = 0.0001, se = TRUE)$se == 0))
})
