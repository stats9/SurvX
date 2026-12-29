# sc_fg_fit through .fg_fit_core() (ADR-012, plan R4): the unified Fine-Gray fit on the expanded data. Oracles: the existing
# fg() paths (entry: Geskus expansion; no entry: Kawaguchi scan), survival::finegray + coxph, identities.

fgc_data <- function(n = 300, seed = 81) {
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
fgc_X <- function(d) as.matrix(d[c("x", "z")])

test_that("entry path: same coefficients and variances as fg() with entry (Geskus)", {
  d <- fgc_data()
  f <- fg(Event(time, status, entry = entry) ~ x + z, d)
  r <- SurvX:::.fg_fit_core(d$time, d$status, fgc_X(d), entry = d$entry, entry_weights = "geskus")
  expect_equal(unname(r$coefficients), unname(coef(f)), tolerance = 1e-8)
  expect_equal(unname(r$vcov_model), unname(f@vcov_model), tolerance = 1e-8)
  expect_equal(unname(r$vcov_robust), unname(f@vcov_robust), tolerance = 1e-8)
  expect_equal(r$loglik, f@loglik, tolerance = 1e-8)
  expect_true(r$converged)
  # without ties the default Zhang weights give the same fit
  z <- SurvX:::.fg_fit_core(d$time, d$status, fgc_X(d), entry = d$entry)
  expect_equal(unname(z$coefficients), unname(r$coefficients), tolerance = 1e-7)
})

test_that("no entry: same coefficients as the Kawaguchi scan of fg() (A = B check)", {
  d <- fgc_data(seed = 82)
  f <- fg(Event(time, status) ~ x + z, d)
  r <- SurvX:::.fg_fit_core(d$time, d$status, fgc_X(d))
  expect_equal(unname(r$coefficients), unname(coef(f)), tolerance = 1e-7)
  expect_equal(unname(r$vcov_model), unname(f@vcov_model), tolerance = 1e-6)
})

test_that("strata, censoring groups and clusters agree with survival::finegray + coxph", {
  skip_if_not_installed("survival")
  d <- fgc_data(seed = 83)
  g <- as.integer(factor(d$g)) - 1L
  fs <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + id + g + cl + strata(g), data = d, etype = "1", id = id)
  rc <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ x + z + strata(g) + cluster(cl), data = fs, weights = fgwt, ties = "breslow")
  r <- SurvX:::.fg_fit_core(d$time, d$status, fgc_X(d), entry = d$entry, strata = g, group = g, cluster = d$cl, entry_weights = "geskus")
  expect_equal(unname(r$coefficients), unname(coef(rc)), tolerance = 1e-7)
  expect_equal(unname(r$vcov_model), unname(rc$naive.var), tolerance = 1e-6)
  expect_equal(unname(r$vcov_robust), unname(vcov(rc)), tolerance = 1e-6)
  # model strata and censoring groups are separate: groups for G and H only, risk sets stratified by g
  r2 <- SurvX:::.fg_fit_core(d$time, d$status, fgc_X(d), entry = d$entry, strata = g, entry_weights = "geskus")
  fp <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + id + g, data = d, etype = "1", id = id)
  rp <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ x + z + strata(g), data = fp, weights = fgwt, ties = "breslow")
  expect_equal(unname(r2$coefficients), unname(coef(rp)), tolerance = 1e-7)
  # baseline at x = 0 against basehaz(centered = FALSE)
  bh <- SurvX:::.fg_fit_baseline(d$time, d$status, fgc_X(d), r2$coefficients, entry = d$entry, strata = g, entry_weights = "geskus")
  b0 <- survival::basehaz(rp, centered = FALSE)             # lists the times of every row; ours the event times of the cause
  key <- function(tm, st) paste(st, format(tm, digits = 17))
  k <- match(key(bh$time, c("a", "b")[bh$stratum + 1L]), key(b0$time, as.character(b0$strata)))
  expect_false(anyNA(k))
  expect_equal(bh$cumhaz, b0$hazard[k], tolerance = 1e-6)
  expect_equal(nrow(bh), sum(d$status == 1L))
})

test_that("offset: the identity x + offset(0.3 x) moves the coefficient by 0.3; offset 0 changes nothing; weights = repeated rows", {
  d <- fgc_data(seed = 84)
  X <- fgc_X(d)
  a <- SurvX:::.fg_fit_core(d$time, d$status, X, entry = d$entry, entry_weights = "geskus")
  b <- SurvX:::.fg_fit_core(d$time, d$status, X, entry = d$entry, offset = 0.3 * d$x, entry_weights = "geskus")
  expect_equal(unname(b$coefficients), unname(a$coefficients) - c(0.3, 0), tolerance = 1e-8)
  expect_equal(unname(b$vcov_model), unname(a$vcov_model), tolerance = 1e-8)
  z <- SurvX:::.fg_fit_core(d$time, d$status, X, entry = d$entry, offset = rep(0, nrow(d)), entry_weights = "geskus")
  expect_identical(z$coefficients, a$coefficients)
  for (kind in c("geskus", "zhang")) {
    w <- SurvX:::.fg_fit_core(d$time, d$status, X, entry = d$entry, weights = d$wt, entry_weights = kind)
    idx <- rep(seq_len(nrow(d)), d$wt)
    e <- SurvX:::.fg_fit_core(d$time[idx], d$status[idx], X[idx, ], entry = d$entry[idx], entry_weights = kind)
    expect_equal(unname(w$coefficients), unname(e$coefficients), tolerance = 1e-7, info = kind)
    expect_equal(unname(w$vcov_model), unname(e$vcov_model), tolerance = 1e-5, info = kind)
  }
  expect_true(all(is.finite(SurvX:::.fg_fit_baseline(d$time, d$status, X, b$coefficients, entry = d$entry, offset = 0.3 * d$x)$cumhaz)))
})

test_that("errors: invalid input", {
  d <- fgc_data(n = 60, seed = 85)
  X <- fgc_X(d)
  expect_error(SurvX:::.fg_fit_core(d$time, d$status, X, weights = c(-1, rep(1, nrow(d) - 1L))))
  expect_error(SurvX:::.fg_fit_core(d$time, d$status, X, offset = c(NA, rep(0, nrow(d) - 1L))))
  expect_error(SurvX:::.fg_fit_core(d$time, rep(0L, nrow(d)), X))
})
