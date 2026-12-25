# fg() with weights, strata(), cluster(), offset(), censoring_strata and entry_weights (ADR-012, plan R4). Oracles: finegray +
# coxph (point estimates, variances, baselines), identities. The core fit itself is tested in test-fg-fit-core.R.

fgi_data <- function(n = 300, seed = 91) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), o = rnorm(n, 0, 0.3), cl = sample(1:60, n, TRUE))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, 0.1 * exp(-0.4 * d$z)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- runif(n, 0, 0.5) * d$time
  d$wt <- sample(1:3, n, TRUE)
  d$id <- seq_len(n)
  d
}

test_that("fg(): strata, cluster and censoring groups agree with finegray + coxph, predict per stratum", {
  skip_if_not_installed("survival")
  d <- fgi_data()
  f <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl), d, entry_weights = "geskus", variance = "robust")
  expect_false(f@scan)
  fs <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + id + g + cl + strata(g), data = d, etype = "1", id = id)
  r <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ x + z + strata(g) + cluster(cl), data = fs, weights = fgwt, ties = "breslow")
  expect_equal(unname(coef(f)), unname(coef(r)), tolerance = 1e-7)
  expect_equal(unname(vcov(f)), unname(vcov(r)), tolerance = 1e-6)
  expect_equal(unname(f@vcov_model), unname(r$naive.var), tolerance = 1e-6)
  # censoring groups default to the model strata; censoring_strata = ~ g says the same, ~ 1-level groups differ
  f2 <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl), d, entry_weights = "geskus", censoring_strata = ~ g)
  expect_equal(coef(f2), coef(f), tolerance = 1e-12)
  f3 <- fg(Event(time, status, entry = entry) ~ x + z + strata(g), d, entry_weights = "geskus", censoring_strata = ~ strata(cl %% 2))
  expect_false(isTRUE(all.equal(unname(coef(f3)), unname(coef(f)), tolerance = 1e-4)))
  # predict: 1 - exp(-H_s(t) exp(x b)) with H_s from basehaz (x = 0)
  nd <- data.frame(x = c(0.2, -0.5), z = c(1, 0), g = c("a", "b"))
  tm <- c(1, 3, 6)
  p <- predict(f, nd, times = tm)
  b0 <- survival::basehaz(r, centered = FALSE)
  for (i in 1:2) {
    bs <- b0[as.character(b0$strata) == nd$g[i], ]
    H <- sapply(tm, function(t) { k <- findInterval(t, bs$time); if (k == 0) 0 else bs$hazard[k] })
    expect_equal(unname(p[i, ]), 1 - exp(-H * exp(sum(coef(f) * c(nd$x[i], nd$z[i])))), tolerance = 1e-6)
  }
  expect_error(predict(f, nd["x"], times = 1))
  expect_output(print(f), "Model strata")
  expect_output(print(f), "clusters")
})

test_that("fg(): offset, weights and the default weight kind", {
  d <- fgi_data(seed = 92)
  a <- fg(Event(time, status, entry = entry) ~ x + z, d)
  expect_identical(a@entry_weights, "zhang")
  b <- fg(Event(time, status, entry = entry) ~ x + z + offset(0.3 * x), d)
  expect_equal(unname(coef(b)), unname(coef(a)) - c(0.3, 0), tolerance = 1e-7)
  nd <- data.frame(x = c(0.4, -1), z = c(0, 1))
  expect_equal(predict(b, nd, times = c(1, 4)), predict(a, nd, times = c(1, 4)), tolerance = 1e-7)
  expect_error(predict(b, nd["z"], times = 1), "x")                       # P1: offset variables must be in newdata
  expect_output(print(b), "Offset")
  # integer weights = repeated rows (no entry: the unified estimator; coefficients and model variance)
  w <- fg(Event(time, status) ~ x + z, d, weights = d$wt)
  idx <- rep(seq_len(nrow(d)), d$wt)
  e <- fg(Event(time, status) ~ x + z, d[idx, ])
  expect_equal(unname(coef(w)), unname(coef(e)), tolerance = 1e-6)
  # with delayed entry and weights, both kinds
  for (k in c("geskus", "zhang")) {
    w2 <- fg(Event(time, status, entry = entry) ~ x + z, d, weights = d$wt, entry_weights = k)
    e2 <- fg(Event(time, status, entry = entry) ~ x + z, d[idx, ], entry_weights = k)
    expect_equal(unname(coef(w2)), unname(coef(e2)), tolerance = 1e-6, info = k)
  }
})

test_that("fg(): bootstrap resamples clusters, is reproducible; invalid use is refused", {
  d <- fgi_data(n = 200, seed = 93)
  f1 <- fg(Event(time, status) ~ x + z + cluster(cl), d, variance = "bootstrap", B = 25, seed = 4, rng = "core")
  f2 <- fg(Event(time, status) ~ x + z + cluster(cl), d, variance = "bootstrap", B = 25, seed = 4, rng = "core")
  expect_identical(vcov(f1), vcov(f2))
  expect_output(print(f1), "whole clusters")
  expect_error(fg(Event(time, status) ~ x + z, d, weights = rep(-1, nrow(d))), "not negative")
  expect_error(fg(Event(time, status) ~ x + z, d, weights = 1:3), "one value per row")
  expect_error(fg(Event(time, status) ~ x + z, d, censoring_strata = "g"), "one-sided formula")
  expect_error(fg(Event(time, status) ~ x + z, d, censoring_strata = ~ nothing_here), "censoring_strata")
  fw <- fg(Event(time, status) ~ x + z, d, weights = d$wt)
  # the default fit (no entry, no modifier) is still the scan
  expect_true(fg(Event(time, status) ~ x + z, d)@scan)
})

test_that("the default variance is analytic with delayed entry and robust without", {
  d <- fgi_data()
  a <- fg(Event(time, status, entry = entry) ~ x + z, d)
  expect_identical(a@variance, "analytic")
  expect_equal(unname(vcov(a)), unname(a@vcov_analytic))
  expect_false(isTRUE(all.equal(unname(vcov(a)), unname(a@vcov_robust), tolerance = 1e-8)))
  expect_identical(fg(Event(time, status, entry = entry) ~ x + z, d, variance = "robust")@variance, "robust")
  d$entry <- NULL
  expect_identical(fg(Event(time, status) ~ x + z, d)@variance, "robust")
})

test_that("censoring groups end with their last observation, as in cmprsk::crr(cengroup =)", {
  set.seed(11); n <- 200
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), site = rep(1:3, length.out = n), zero = 0)
  t1 <- rexp(n, 0.12 * exp(0.6 * d$x)); t2 <- rexp(n, 0.1); cs <- runif(n, 1, c(8, 12, 16)[d$site])
  d$time <- pmin(t1, t2, cs); d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d <- d[!(d$site == 1 & d$time > max(d$time[d$site == 1 & d$status > 0])), ]        # the last observation of site 1 is an event
  expect_gt(max(d$time[d$status == 1]), max(d$time[d$site == 1]))
  f <- fg(Event(time, status) ~ x + z, d, censoring_strata = ~ site)
  g <- fg(Event(time, status, entry = zero) ~ x + z, d, censoring_strata = ~ site)
  expect_equal(coef(f), coef(g), tolerance = 1e-9); expect_equal(f@loglik, g@loglik, tolerance = 1e-11)
  skip_if_not_installed("cmprsk")
  r <- cmprsk::crr(d$time, d$status, as.matrix(d[c("x", "z")]), cengroup = d$site, gtol = 1e-10, maxiter = 30)
  expect_equal(unname(coef(f)), unname(r$coef), tolerance = 1e-7)
  expect_equal(sqrt(diag(unname(vcov(f)))), sqrt(diag(r$var)), tolerance = 5e-3)      # crrvv is not the derivative in the weights with several groups
  # weights that are not whole numbers: twice the weights is the same fit, and a change of 1e-6 in one weight does not make it jump
  v <- 0.5 + (seq_len(nrow(d)) %% 7) / 9
  for (k in c("zhang", "geskus")) {
    h <- lapply(list(v, v / 3, replace(v, 5L, v[5L] + 1e-6)), function(u) fg(Event(time, status, entry = zero) ~ x + z, d, censoring_strata = ~ site, weights = u, entry_weights = k))
    p <- fg(Event(time, status) ~ x + z, d, censoring_strata = ~ site, weights = v)
    expect_equal(coef(h[[1L]]), coef(p), tolerance = 1e-9); expect_equal(coef(h[[2L]]), coef(p), tolerance = 1e-9)
    expect_equal(coef(h[[3L]]), coef(p), tolerance = 1e-6)
  }
})
