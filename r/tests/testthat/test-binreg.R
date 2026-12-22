# cifreg_binom(): direct binomial regression of the cumulative incidence at one time (ADR-014)
.binreg_data <- function(n = 300, seed = 3) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = rbinom(n, 1, 0.4))
  pr <- 1 - 0.4^exp(0.5 * d$x - 0.5 * d$z)
  cause <- ifelse(runif(n) < pr, 1L, 2L)
  t0 <- ifelse(cause == 1, -log(1 - runif(n) * 0.9999) / (0.8 * exp(0.3 * d$x)), -log(runif(n)) / 0.4)
  cens <- -log(runif(n)) / (0.2 * exp(0.4 * d$x + 0.5 * d$z))
  d$time <- pmin(t0, cens); d$status <- ifelse(t0 <= cens, cause, 0L)
  d
}

test_that("the analytic influence equals the numerical jackknife of the case weights (censoring model re-fitted)", {
  d <- .binreg_data(120)
  for (lk in c("logit", "cloglog")) for (cz in list(NULL, ~ z)) {
    f <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3, link = lk, censoring = cz, weights = 0.5 + d$g)
    w0 <- 0.5 + d$g
    X <- f@X
    czm <- if (is.null(cz)) NULL else as.matrix(d[, "z", drop = FALSE])
    base <- .binreg_core(f@time, f@status, X, 1L, 3, lk, w0, NULL, NULL, czm, NULL, infl = TRUE)
    h <- 1e-5
    for (l in c(2L, 17L, 63L)) {
      wp <- w0; wm <- w0; wp[l] <- wp[l] + h; wm[l] <- wm[l] - h
      bp <- .binreg_core(f@time, f@status, X, 1L, 3, lk, wp, NULL, NULL, czm, NULL)$coefficients
      bm <- .binreg_core(f@time, f@status, X, 1L, 3, lk, wm, NULL, NULL, czm, NULL)$coefficients
      num <- w0[l] * (bp - bm) / (2 * h)
      expect_lt(max(abs(num - base$infl[l, ])), 1e-8)
    }
    expect_lt(max(abs(crossprod(base$infl) - base$vcov_analytic)), 1e-12)
  }
})

test_that("the complementary log-log fit solves its estimating equation", {
  d <- .binreg_data(250)
  f <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3, link = "cloglog")
  yw <- f@ipcw * as.numeric(f@status == 1L & f@time <= 3)
  X <- f@X
  nll <- function(b) { u <- exp(drop(X %*% b)); -sum(ifelse(yw > 0, yw * log(expm1(u)), 0) - u) }
  o <- stats::optim(rep(0, 3), nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 500))
  expect_lt(max(abs(unname(coef(f)) - o$par)), 1e-5)
})

test_that("identities: integer weights = repeated rows, offset 0 = none, zero weight = removed row", {
  d <- .binreg_data(150)
  k <- rep(1:2, length.out = nrow(d)); k[1:5] <- 3L
  f1 <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3, weights = k)
  f2 <- cifreg_binom(Event(time, status) ~ x + z, d[rep(seq_len(nrow(d)), k), ], time = 3)
  expect_lt(max(abs(coef(f1) - coef(f2))), 1e-9)
  d$o0 <- 0
  f3 <- cifreg_binom(Event(time, status) ~ x + z + offset(o0), d, time = 3)
  f4 <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3)
  expect_identical(unname(coef(f3)), unname(coef(f4)))
  w <- rep(1, nrow(d)); w[1:10] <- 0
  f5 <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3, weights = w)
  f6 <- cifreg_binom(Event(time, status) ~ x + z, d[-(1:10), ], time = 3)
  expect_lt(max(abs(coef(f5) - coef(f6))), 1e-9)
})

test_that("predict() returns the risk at the time and the argument errors are clear", {
  d <- .binreg_data(200)
  f <- cifreg_binom(Event(time, status) ~ x + z, d, time = 3)
  nd <- data.frame(x = c(-1, 0, 1), z = c(0, 1, 1))
  expect_equal(unname(predict(f, nd)), unname(stats::plogis(coef(f)[1] + coef(f)[2] * nd$x + coef(f)[3] * nd$z)), tolerance = 1e-12)
  expect_equal(unname(predict(f, nd, type = "lp")), unname(coef(f)[1] + coef(f)[2] * nd$x + coef(f)[3] * nd$z), tolerance = 1e-12)
  expect_error(cifreg_binom(Event(time, status) ~ x, d), "time must be")
  expect_error(cifreg_binom(Event(time, status) ~ x, d, time = -1), "time must be")
  expect_error(cifreg_binom(Event(time, status) ~ strata(g) + x, d, time = 3), "strata[(][)] is not available")
  expect_error(cifreg_binom(Event(time, status) ~ x, d, time = 1e-6), "no event|cause")
  expect_true(is.data.frame(estimates(f)))
  expect_output(print(f), "Direct binomial regression")
})

test_that("the evaluators take the risk of a cifreg_binom() fit at its own time", {
  set.seed(8); n <- 200
  d <- data.frame(x = rnorm(n))
  t1 <- rexp(n, 0.1 * exp(0.6 * d$x)); t2 <- rexp(n, 0.06); cc <- runif(n, 1, 25)
  d$time <- pmin(t1, t2, cc); d$status <- ifelse(d$time == cc, 0, ifelse(d$time == t1, 1, 2))
  f <- cifreg_binom(Event(time, status) ~ x, d, time = 5)
  p <- as.double(predict(f, d))
  a <- decision_curve(f, data = d, time = d$time, status = d$status, t = 5)
  b <- decision_curve(list(model = p), d$time, d$status, t = 5)
  expect_equal(a$table, b$table)
  expect_equal(cindex(f, newdata = d, times = 5)$cindex, cindex(p, d$time, d$status)$cindex)
  expect_error(decision_curve(f, data = d, t = 9), "at time 5 only")
  expect_error(cindex(f, newdata = d, times = 9), "at time 5 only")
})
