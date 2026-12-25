# cum_resid_test(): score process over time of directcif() joint fits (Li, Scheike & Zhang 2015, sec. 2.1; extension ADR-030).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
skip_if_not_installed("survival")

test_that("the observed process, its variance and the supremum are consistent", {
  d <- sim_dc_joint(400, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  expect_true(fit@converged)
  r <- cum_resid_test(fit, B = 200, seed = 3, rng = "core", max_grid = 50L)
  expect_true(S7::S7_inherits(r, SurvX:::CumResidTest))
  tab <- as.data.frame(r)
  expect_equal(tab$cause, c(1, 1, 1, 2, 2, 2))
  expect_equal(tab$term, c("x", "z", "all", "x", "z", "all"))
  expect_true(all(tab$p > 0 & tab$p <= 1))
  isb <- which(fit@index$role == "beta")
  expect_equal(tab$stat[tab$term == "x" & tab$cause == 1], max(abs(r@observed[, isb[1]])))
  expect_equal(tab$stat[tab$term == "all" & tab$cause == 1], max(abs(r@observed[, isb[1]]) + abs(r@observed[, isb[2]])))
  # the process is the score of the data censored at t: near the end of the follow-up it returns to zero
  expect_lt(abs(r@observed[nrow(r@observed), isb[1]]), 3)
  expect_equal(length(r@grid), 50L)
  expect_true(all(diff(r@grid) > 0))
  expect_equal(dim(r@simulated), c(50L, length(coef(fit)), 20L))
  expect_true(all(attr(r@observed, "var")[, isb] > 0))
})

test_that("rng = 'core' reproduces and the seed matters", {
  d <- sim_dc_joint(300, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  a <- cum_resid_test(fit, B = 150, seed = 5, rng = "core", max_grid = 30L)
  b <- cum_resid_test(fit, B = 150, seed = 5, rng = "core", max_grid = 30L)
  c2 <- cum_resid_test(fit, B = 150, seed = 6, rng = "core", max_grid = 30L)
  expect_identical(a@table, b@table)
  expect_identical(a@observed, b@observed)
  expect_false(identical(a@table$p, c2@table$p))
  expect_identical(a@observed, c2@observed)             # the observed process does not depend on the seed
  expect_error(cum_resid_test(fit, B = 150, rng = "core"), "needs a whole number")
})

test_that("entry times, weights, clusters and the plot work", {
  d <- sim_dc_joint(300, al = c(0, 0))
  d$e <- pmin(d$time * 0.3, 0.4)
  f1 <- directcif(Event(time, status, entry = e) ~ x + z, data = d, link = "PH")
  r1 <- cum_resid_test(f1, B = 100, seed = 1, rng = "core", max_grid = 20L)
  expect_true(all(is.finite(r1@observed)))
  f2 <- directcif(Event(time, status) ~ x + z, data = d, link = "PH", weights = d$w)
  r2 <- cum_resid_test(f2, B = 100, seed = 1, rng = "core", max_grid = 20L)
  expect_true(all(is.finite(r2@table$stat)))
  f3 <- directcif(Event(time, status) ~ x + z + cluster(id), data = d, link = "PH")
  r3 <- cum_resid_test(f3, B = 100, seed = 1, rng = "core", max_grid = 20L)
  expect_true(all(is.finite(r3@table$stat)))
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(r1))
  expect_silent(plot(r1, term = "x", cause = 1))
  expect_error(plot(r1, term = "nope"), "no coefficient")
  expect_output(print(r1), "Cumulative-residual check")
})

test_that("a time-varying effect is detected", {
  set.seed(4)
  n <- 600
  x <- runif(n, -1, 1); cens <- runif(n, 0, 8); v <- runif(n)
  a1 <- 0.35; r1 <- 0.5
  H1 <- function(t, xx) a1 * r1 * integrate(function(s) exp(-r1 * s + (0.9 - 0.45 * s) * xx), 0, t)$value
  F1inf <- 1 - exp(-vapply(x, function(xx) H1(60, xx), 0))
  time <- rep(Inf, n)
  for (i in which(v < F1inf)) time[i] <- uniroot(function(t) H1(t, x[i]) - (-log1p(-v[i])), c(0, 60), tol = 1e-10)$root
  d <- data.frame(time = pmin(time, cens), x = x, status = ifelse(time <= cens, 1L, 2L * (v > 0.9 & time > cens) * 0L))
  d$status[time > cens] <- 0L
  fit <- suppressWarnings(directcif(Event(time, status) ~ x, data = d, link = "PH"))
  r <- cum_resid_test(fit, B = 500, seed = 1, rng = "core")
  expect_lt(r@table$p[1], 0.01)
})

test_that("combinations without meaning stop with a clear message", {
  d <- sim_dc_joint(300, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  fb <- directcif(Event(time, status) ~ x, data = d, link = "PH")      # only a binary covariate
  expect_error(cum_resid_test(fb, type = "covariate", B = 100, seed = 1, rng = "core"), "no continuous covariate")
  expect_error(cum_resid_test(fit, type = "omnibus", B = 100, seed = 1, rng = "core", max_grid_t = 1), "max_grid_t")
  expect_error(cum_resid_test(survival::coxph(survival::Surv(time, status == 1) ~ x, d)), "takes a directcif")
  fw <- directcif(Event(time, status) ~ x + z, data = d, link = "PH", estimation = "weighted")
  fc <- directcif(Event(time, status) ~ x + z, data = d, link = "PH", estimation = "constrained")
  expect_error(cum_resid_test(fc), "constrained")
  expect_error(cum_resid_test(fit, B = 10), "at least 100")
  expect_error(cum_resid_test(fit, max_grid = 1), "at least 2")
  expect_error(predict(cum_resid_test(fit, B = 100, seed = 1, rng = "core", max_grid = 10L)), "not defined")
})

test_that("residuals over a covariate, the linear predictor and the omnibus process: structure, values, reproducibility", {
  d <- sim_dc_joint(400, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  for (ty in c("covariate", "link", "omnibus")) {
    r <- cum_resid_test(fit, type = ty, B = 150, seed = 3, rng = "core", max_grid = 30L, max_grid_t = 6L, nkeep = 4L)
    expect_true(S7::S7_inherits(r, SurvX:::CumResidTest))
    tab <- as.data.frame(r)
    expect_equal(tab$cause, c(1, 2))
    expect_true(all(tab$p > 0 & tab$p <= 1))
    expect_false("x" %in% tab$term)                        # x is binary: no process over it
    expect_equal(length(r@observed), nrow(tab))
    for (k in seq_along(r@observed)) {
      rec <- r@observed[[k]]
      expect_equal(tab$stat[k], max(abs(rec$observed)))
      expect_true(all(diff(rec$grid_z) > 0))
      expect_equal(dim(rec$simulated), c(length(rec$grid_t), length(rec$grid_z), 4L))
      expect_true(all(attr(rec$observed, "var") >= 0))
    }
    a <- cum_resid_test(fit, type = ty, B = 150, seed = 3, rng = "core", max_grid = 30L, max_grid_t = 6L, nkeep = 4L)
    expect_identical(a@table, r@table)
    c2 <- cum_resid_test(fit, type = ty, B = 150, seed = 4, rng = "core", max_grid = 30L, max_grid_t = 6L, nkeep = 4L)
    expect_identical(c2@observed[[1L]]$observed, r@observed[[1L]]$observed)   # the observed process does not depend on the seed
    expect_output(print(r), "Cumulative-residual check")
  }
  r <- cum_resid_test(fit, type = "omnibus", B = 100, seed = 1, rng = "core", max_grid_t = 6L)
  expect_equal(length(r@observed[[1L]]$grid_t), 7L)             # six event times plus the last follow-up time
  expect_equal(r@observed[[1L]]$grid_t[7L], max(d$time))
})

test_that("the cumulated residual at the end of follow-up equals the sum of N - Lambda from the incidences", {
  # one subject per threshold: successive differences of the process over a covariate are the residuals of the subjects
  d <- sim_dc_joint(80, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  r <- cum_resid_test(fit, type = "covariate", B = 100, seed = 1, rng = "core", max_grid = 200L)
  rec <- r@observed[[1L]]
  o <- order(d$z)
  q <- diff(c(0, rec$observed[1L, ]))
  Fk <- function(i, k, u) as.numeric(predict(fit, newdata = d[i, , drop = FALSE], times = u, cause = k))
  hz <- function(i, u) { h <- 1e-5 * u; (Fk(i, 1, u + h) - Fk(i, 1, u - h)) / (2 * h) / (1 - Fk(i, 1, u) - Fk(i, 2, u)) }
  for (i in o[1:6]) {
    ref <- (d$status[i] == 1L) - integrate(Vectorize(function(u) hz(i, u)), 1e-12, d$time[i], rel.tol = 1e-10, subdivisions = 500L)$value
    expect_equal(q[match(i, o)], ref, tolerance = 1e-6)
  }
})

test_that("entry times, weights and clusters work for the residual processes; a misfit is detected", {
  d <- sim_dc_joint(300, al = c(0, 0))
  d$e <- pmin(d$time * 0.3, 0.4)
  f1 <- directcif(Event(time, status, entry = e) ~ x + z, data = d, link = "PH")
  for (ty in c("covariate", "link", "omnibus")) expect_true(all(is.finite(cum_resid_test(f1, type = ty, B = 100, seed = 1, rng = "core", max_grid = 20L, max_grid_t = 5L)@table$stat)))
  f2 <- directcif(Event(time, status) ~ x + z, data = d, link = "PH", weights = d$w)
  expect_true(all(is.finite(cum_resid_test(f2, type = "covariate", B = 100, seed = 1, rng = "core", max_grid = 20L)@table$stat)))
  f3 <- directcif(Event(time, status) ~ x + z + cluster(id), data = d, link = "PH")
  expect_true(all(is.finite(cum_resid_test(f3, type = "omnibus", B = 100, seed = 1, rng = "core", max_grid = 20L, max_grid_t = 5L)@table$stat)))
  pdf(NULL); on.exit(dev.off())
  r1 <- cum_resid_test(f1, type = "covariate", B = 100, seed = 1, rng = "core", max_grid = 20L)
  expect_silent(plot(r1)); expect_silent(plot(r1, term = "z", cause = 1))
  expect_error(plot(r1, term = "nope"), "no coefficient or process.*terms: z")
  expect_silent(plot(cum_resid_test(f1, type = "link", B = 100, seed = 1, rng = "core", max_grid = 20L)))
  expect_silent(plot(cum_resid_test(f1, type = "omnibus", B = 100, seed = 1, rng = "core", max_grid = 20L, max_grid_t = 5L)))
  # a quadratic effect fitted as linear
  set.seed(8)
  n <- 700
  x <- runif(n, -2, 2); cens <- runif(n, 0, 10)
  t1 <- rexp(n, 0.15 * exp(0.9 * x^2 - 1)); t2 <- rexp(n, 0.08)
  time <- pmin(t1, t2, cens)
  dq <- data.frame(time = time, x = x, status = ifelse(time == cens, 0L, ifelse(time == t1, 1L, 2L)))
  fq <- suppressWarnings(directcif(Event(time, status) ~ x, data = dq, baseline = "gompertz", link = "PH"))
  rq <- cum_resid_test(fq, type = "covariate", B = 500, seed = 1, rng = "core")
  expect_lt(rq@table$p[rq@table$cause == 1], 0.01)
})

test_that("weighted estimator: the four processes, structure and reproducibility", {
  d <- sim_dc_joint(300, al = c(0, 0))
  fw <- directcif(Event(time, status) ~ x + z, data = d, link = "PH", estimation = "weighted")
  for (ty in c("time", "covariate", "link", "omnibus")) {
    r1 <- cum_resid_test(fw, type = ty, B = 120, seed = 4, rng = "core", max_grid = 12L, max_grid_t = 5L, nkeep = 3L)
    r2 <- cum_resid_test(fw, type = ty, B = 120, seed = 4, rng = "core", max_grid = 12L, max_grid_t = 5L, nkeep = 3L)
    expect_true(S7::S7_inherits(r1, SurvX:::CumResidTest))
    expect_identical(r1@table, r2@table)
    expect_true(all(r1@table$p > 0 & r1@table$p <= 1))
    expect_true(all(r1@table$cause == 1))
    expect_output(print(r1), "weighted fit")
    expect_silent(grDevices::pdf(NULL)); plot(r1); grDevices::dev.off()
  }
  expect_equal(nrow(cum_resid_test(fw, type = "time", B = 100, seed = 1, rng = "core", max_grid = 6L)@table), 3L)   # x, z, all
})

test_that("weighted estimator: the observed score process is the score of the weighted rows cut at t (independent rows)", {
  set.seed(8); n <- 60
  x <- runif(n, -1, 1); t1 <- rexp(n, 0.2 * exp(0.5 * x)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8)
  time <- pmin(t1, t2, cens); d <- data.frame(time = time, x = x, status = ifelse(time == cens, 0L, ifelse(time == t1, 1L, 2L)))
  fit <- suppressWarnings(directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PH", estimation = "weighted", tol = 1e-12))
  th <- coef(fit); tmax <- max(d$time)
  Gf <- function(s) summary(survival::survfit(survival::Surv(time, status == 0) ~ 1, data = d), times = s, extend = TRUE)$surv
  R <- NULL
  for (i in seq_len(n)) {
    if (d$status[i] != 2L) { R <- rbind(R, data.frame(id = i, start = 0, stop = d$time[i], status = as.integer(d$status[i] == 1L), w = 1)); next }
    R <- rbind(R, data.frame(id = i, start = 0, stop = d$time[i], status = 0L, w = 1))
    ct <- sort(unique(d$time[d$status == 0L])); cuts <- unique(c(d$time[i], ct[ct > d$time[i]], tmax))
    for (k in seq_len(length(cuts) - 1L)) R <- rbind(R, data.frame(id = i, start = cuts[k], stop = cuts[k + 1], status = 0L, w = Gf(cuts[k]) / Gf(d$time[i])))
  }
  ll <- function(th, t) {
    rho <- th[1]; tau <- exp(th[2]); eta <- th[3] * d$x[R$id]
    U <- function(s) tau * expm1(rho * s) / rho
    sum(R$w * ((R$status == 1L & R$stop <= t) * log(exp(eta) * tau * exp(rho * R$stop)) - exp(eta) * (U(pmin(R$stop, t)) - U(pmin(R$start, t)))))
  }
  # efficient score of beta: the projection on the score of the baseline removed (ADR-040), H from second differences
  num <- function(t) vapply(1:3, function(j) { h <- 1e-6; e <- numeric(3); e[j] <- h; (ll(th + e, t) - ll(th - e, t)) / (2 * h) }, 0)
  r <- cum_resid_test(fit, type = "time", B = 100, seed = 1, rng = "core", max_grid = 6L, nkeep = 0L)
  raw <- sweep(r@observed, 2, r@sd, "/")
  ref <- t(sapply(r@grid, num))
  he <- function(a, b) { h <- 1e-4; ea <- eb <- numeric(3); ea[a] <- h; eb[b] <- h
    -(ll(th + ea + eb, tmax) - ll(th + ea - eb, tmax) - ll(th - ea + eb, tmax) + ll(th - ea - eb, tmax)) / (4 * h^2) }
  H <- outer(1:3, 1:3, Vectorize(he))
  ref[, 3] <- ref[, 3] - ref[, 1:2] %*% solve(H[1:2, 1:2], H[1:2, 3])
  expect_lt(max(abs(raw - ref)) / max(abs(raw)), 1e-5)
  rc <- cum_resid_test(fit, type = "covariate", B = 100, seed = 1, rng = "core")
  rec <- rc@observed[[1L]]
  qi <- vapply(seq_len(n), function(i) {
    rr <- R[R$id == i, ]
    (d$status[i] == 1L) - sum(rr$w * exp(th[3] * d$x[i]) * exp(th[2]) * (expm1(th[1] * rr$stop) - expm1(th[1] * rr$start)) / th[1])
  }, 0)
  expect_lt(max(abs(rec$observed[1L, ] - vapply(rec$grid_z, function(z) sum(qi[d$x <= z]), 0))), 1e-8)
})

test_that("weighted estimator: entry, censoring models, groups, weights and clusters run, and a quadratic misfit is found", {
  set.seed(9); n <- 160
  x <- runif(n, -1, 1); z <- rnorm(n); g <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.2 * exp(0.5 * x)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8) * exp(0.2 * z)
  time <- pmin(t1, t2, cens)
  d <- data.frame(time = time, x = x, z = z, g = g, status = ifelse(time == cens, 0L, ifelse(time == t1, 1L, 2L)))
  d$e <- pmin(runif(n, 0, 1), d$time * 0.5); d$id <- rep(seq_len(n / 2), each = 2); d$w <- runif(n, 0.5, 2)
  fits <- list(
    entry = directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted"),
    geskus = directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted", entry_weights = "geskus"),
    cox = directcif(Event(time, status) ~ x + z, d, estimation = "weighted", censoring = ~ z),
    coxentry = directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted", censoring = ~ z, truncation = ~ x),
    groups = directcif(Event(time, status) ~ x + z + strata(g), d, estimation = "weighted", censoring_strata = ~ g),
    weights = directcif(Event(time, status) ~ x + z, d, estimation = "weighted", weights = d$w),
    cluster = directcif(Event(time, status) ~ x + z + cluster(id), d, estimation = "weighted"))
  for (nm in names(fits)) for (ty in c("time", "omnibus")) {
    r <- cum_resid_test(fits[[nm]], type = ty, B = 100, seed = 2, rng = "core", max_grid = 8L, max_grid_t = 4L, nkeep = 0L)
    expect_true(all(is.finite(r@table$stat)) && all(r@table$p > 0), info = paste(nm, ty))
  }
  # a quadratic effect of x fitted as linear
  m <- 500
  x2 <- runif(m, -1, 1); y1 <- rexp(m, 0.2 * exp(0.6 * x2 + 1.2 * (x2^2 - 1 / 3))); y2 <- rexp(m, 0.15); ce <- runif(m, 0, 6)
  tt <- pmin(y1, y2, ce); dq <- data.frame(time = tt, x = x2, z = rnorm(m), status = ifelse(tt == ce, 0L, ifelse(tt == y1, 1L, 2L)))
  fq <- suppressWarnings(directcif(Event(time, status) ~ x + z, dq, baseline = "gompertz", link = "PH", estimation = "weighted"))
  rq <- cum_resid_test(fq, type = "covariate", B = 300, seed = 5, rng = "core", max_grid = 30L)
  expect_lt(rq@table$p[rq@table$term == "x"], 0.05)
})

test_that("origin and unit of the covariates and the unit of time change no result (ADR-040)", {
  d <- sim_dc_joint(300, al = c(0, 0))
  forms <- list(d, transform(d, z = z + 1e4), transform(d, z = z * 1e6 - 3), transform(d, time = time * 1e6))
  for (est in c("joint", "weighted")) for (ty in c("time", "covariate", "link", "omnibus")) {
    r <- lapply(forms, function(D) cum_resid_test(directcif(Event(time, status) ~ x + z, D, link = "PH", estimation = est), type = ty, B = 100,
                                                  seed = 2, rng = "core", max_grid = 15L, max_grid_t = 5L))
    for (k in 2:4) {
      expect_equal(r[[k]]@table$p, r[[1L]]@table$p)
      expect_equal(r[[k]]@table$stat, r[[1L]]@table$stat, tolerance = 1e-5)
    }
  }
})

test_that("figures: a single kept path, no path, and causes or terms that were not tested", {
  d <- sim_dc_joint(300, al = c(0, 0))
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "PH")
  pdf(NULL); on.exit(dev.off())
  for (k in 0:1) for (ty in c("time", "covariate")) {
    r <- cum_resid_test(fit, type = ty, B = 100, seed = 1, rng = "core", max_grid = 15L, nkeep = k)
    expect_silent(plot(r))
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(r)))
  }
  expect_error(plot(r, cause = c(1, 9)), "cause 9 was not tested; causes: 1, 2")
  expect_error(plot(r, term = c("z", "zz")), "zz; terms: z")
})
