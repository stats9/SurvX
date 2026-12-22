# time_effects() with offset() (cox, csc) and with fg() weights, strata(), cluster(), offset() (ADR-011/012, plan R4).
# Identity: offset(0.3 * x) only shifts the coefficient of x by -0.3 (a constant) in every form, so the fitted effects, the
# screening and the predictions must equal those of the model without the offset (newdata then carries 0.3 * x via the offset).
# Integer weights = repeated rows for fg.

tef_data <- function(n = 170, seed = 51) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), cl = sample(1:60, n, TRUE))
  t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1 * exp(-0.4 * d$z)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- runif(n, 0, 0.3) * d$time
  d$wt <- sample(1:3, n, TRUE)
  d
}

tef_same <- function(a, b, fixx = 0.3, tol = 1e-6) {
  ua <- a@units[[1L]]$final$coefficients; ub <- b@units[[1L]]$final$coefficients
  expect_equal(unname(ua[-1L]), unname(ub[-1L]), tolerance = tol)
  expect_equal(unname(ua[1L]), unname(ub[1L]) - fixx, tolerance = tol)
}

test_that("time_effects(): cox() with an offset = the model without it, shifted", {
  d <- tef_data()
  fo <- cox(Event(time, status == 1) ~ x + z + offset(0.3 * x), d)
  fp <- cox(Event(time, status == 1) ~ x + z, d)
  to <- time_effects(fo, forms = c("constant", "log"), fix = list(x = "log"))
  tp <- time_effects(fp, forms = c("constant", "log"), fix = list(x = "log"))
  tef_same(to, tp)
  nd <- data.frame(x = c(0.4, -1), z = c(1, 0))
  expect_equal(predict(to, nd, times = c(1, 3)), predict(tp, nd, times = c(1, 3)), tolerance = 1e-6)
  expect_error(predict(to, nd["z"], times = 1), "x")                       # P1
  expect_no_error(time_effects(fo, forms = c("constant", "log"), bootstrap = 20, seed = 2, rng = "core"))
})

test_that("time_effects(): csc() with shared and cause offsets", {
  d <- tef_data(seed = 52)
  fo <- csc(Event(time, status) ~ x + z + offset(0.3 * x), d)
  fp <- csc(Event(time, status) ~ x + z, d)
  to <- time_effects(fo, forms = c("constant", "log"), fix = list(x = "log"))
  tp <- time_effects(fp, forms = c("constant", "log"), fix = list(x = "log"))
  for (q in 1:2) {
    ca <- to@units[[q]]$final$coefficients; cb <- tp@units[[q]]$final$coefficients
    expect_equal(unname(ca[-1L]), unname(cb[-1L]), tolerance = 1e-6)
    expect_equal(unname(ca[1L]), unname(cb[1L]) - 0.3, tolerance = 1e-6)
  }
  nd <- data.frame(x = c(0.4, -1), z = c(1, 0))
  for (k in 1:2) expect_equal(predict(to, nd, times = c(1, 3), cause = k), predict(tp, nd, times = c(1, 3), cause = k), tolerance = 1e-6)
  # cause_offset: the offset of cause 1 only
  fc <- csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = ~ 0.3 * x))
  tc <- time_effects(fc, forms = c("constant", "log"), fix = list(x = "log"))
  expect_equal(unname(tc@units[[1L]]$final$coefficients[1L]), unname(tp@units[[1L]]$final$coefficients[1L]) - 0.3, tolerance = 1e-6)
  expect_equal(unname(tc@units[[2L]]$final$coefficients), unname(tp@units[[2L]]$final$coefficients), tolerance = 1e-6)
})

test_that("time_effects(): fg() with weights, strata, cluster and offset", {
  d <- tef_data(seed = 53)
  fo <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl) + offset(0.3 * x), d, weights = d$wt)
  fp <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl), d, weights = d$wt)
  to <- time_effects(fo, forms = c("constant", "log"), fix = list(x = "log"))
  tp <- time_effects(fp, forms = c("constant", "log"), fix = list(x = "log"))
  tef_same(to, tp)
  nd <- data.frame(x = c(0.4, -1), z = c(1, 0), g = c("a", "b"))
  expect_equal(predict(to, nd, times = c(1, 3)), predict(tp, nd, times = c(1, 3)), tolerance = 1e-6)
  # strata matter: dropping them changes the fit
  fs <- fg(Event(time, status, entry = entry) ~ x + z, d, weights = d$wt)
  ts <- time_effects(fs, forms = c("constant", "log"), fix = list(x = "log"))
  expect_false(isTRUE(all.equal(unname(ts@units[[1L]]$final$coefficients), unname(tp@units[[1L]]$final$coefficients), tolerance = 1e-4)))
  # integer weights = repeated rows (no entry)
  fw <- fg(Event(time, status) ~ x + z, d, weights = d$wt)
  fr <- fg(Event(time, status) ~ x + z, d[rep(seq_len(nrow(d)), d$wt), ])
  tw <- time_effects(fw, forms = c("constant", "log"), fix = list(x = "log"))
  tr <- time_effects(fr, forms = c("constant", "log"), fix = list(x = "log"))
  expect_equal(unname(tw@units[[1L]]$final$coefficients), unname(tr@units[[1L]]$final$coefficients), tolerance = 1e-4)
  expect_no_error(time_effects(fo, forms = c("constant", "log"), bootstrap = 20, seed = 2, rng = "core"))
})
