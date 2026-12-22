# cif_data() / cif_plot() for csc() models with offset() and cause_offset (ADR-011, plan R3, option A of 2026-11-30):
# newdata rows carry their own offsets (P1), the typical profile has the mean offset, the average over the sample uses the
# offsets of the sample, type = "unadjusted" ignores the offset. Oracle: one survival::coxph per cause + survfit(newdata);
# identities need no oracle.

cif_off_data <- function(n = 240, seed = 31) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), o = rnorm(n, 0, 0.4), o1 = runif(n, -0.4, 0.4), g1 = "a")
  t1 <- rexp(n, 0.08 * exp(0.5 * d$x + d$o + d$o1)); t2 <- rexp(n, 0.06 * exp(-0.4 * d$z + d$o))
  cs <- runif(n, 0, 25)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$time <- round(d$time, 1) + 0.1
  d
}

# CIF of cause k at `times` for the rows of nd, from per-cause coxph fits (Breslow, exp(-sum H) survival): rows x times
cif_off_oracle <- function(fits, nd, times, k) {
  sfs <- lapply(fits, function(f) survival::survfit(f, newdata = nd))
  grid <- sort(unique(unlist(lapply(sfs, function(s) s$time))))
  Hat <- function(sf, t) {
    H <- as.matrix(sf$cumhaz); idx <- findInterval(t, sf$time)
    out <- matrix(0, length(t), ncol(H)); out[idx > 0, ] <- H[idx[idx > 0], , drop = FALSE]; out
  }
  Hs <- lapply(sfs, Hat, t = grid)
  Hall <- Reduce(`+`, Hs)
  Sprev <- exp(-rbind(0, Hall[-nrow(Hall), , drop = FALSE]))
  dHk <- Hs[[k]] - rbind(0, Hs[[k]][-nrow(Hs[[k]]), , drop = FALSE])
  F <- apply(Sprev * dHk, 2L, cumsum)
  idx <- findInterval(times, grid)
  sapply(seq_along(times), function(j) if (idx[j] == 0L) rep(0, ncol(F)) else F[idx[j], ])
}

cif_est <- function(cd, k) {
  s <- cd[cd$cause == k, ]
  tapply(s$cif, list(s$profile, s$time), sum)
}

test_that("cif_data(): newdata curves of a csc() model with offsets agree with coxph + survfit", {
  skip_if_not_installed("survival")
  d <- cif_off_data()
  fit <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow", product_limit = FALSE,
             cause_offset = list("1" = ~ o1))
  nd <- data.frame(x = c(-0.5, 0.8), z = c(0, 1), o = c(0.3, -0.2), o1 = c(0.1, 0.25))
  tm <- c(2, 5, 10, 20)
  cd <- cif_data(fit, newdata = nd, times = tm, conf.int = FALSE)
  b1 <- survival::coxph(Surv(time, status == 1) ~ x + z + offset(o + o1), d, ties = "breslow")
  b2 <- survival::coxph(Surv(time, status == 2) ~ x + z + offset(o), d, ties = "breslow")
  nd1 <- transform(nd, os1 = o + o1, os2 = o)
  # survfit(newdata) takes the offset of the new rows from the variables used in the fitted offset term
  f1 <- survival::coxph(Surv(time, status == 1) ~ x + z + offset(os1), transform(d, os1 = o + o1), ties = "breslow")
  f2 <- survival::coxph(Surv(time, status == 2) ~ x + z + offset(os2), transform(d, os2 = o), ties = "breslow")
  for (k in 1:2) {
    ora <- cif_off_oracle(list(f1, f2), nd1, tm, k)
    got <- do.call(rbind, lapply(seq_len(nrow(nd)), function(i) cd$cif[cd$cause == k][(i - 1) * length(tm) + seq_along(tm)]))
    expect_equal(unname(got), unname(ora), tolerance = 1e-7)
  }
  expect_equal(unname(coef(fit)[[1]]), unname(coef(b1)), tolerance = 1e-7)
  # P1: newdata without the offset variables is an error, never a silent zero
  expect_error(cif_data(fit, newdata = nd[c("x", "z", "o")], times = tm, conf.int = FALSE), "o1")
  expect_error(cif_data(fit, newdata = nd[c("x", "z", "o1")], times = tm, conf.int = FALSE), "o")
})

test_that("cif_data(): marginal and typical-profile curves with offsets, core path = general path", {
  skip_if_not_installed("survival")
  d <- cif_off_data()
  fit <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow", cause_offset = list("1" = ~ o1))
  tm <- c(3, 8, 15)
  mg <- cif_data(fit, type = "marginal", times = tm, conf.int = FALSE)
  pr <- predict(fit, d, times = tm, cause = 1)
  expect_equal(unname(mg$cif[mg$cause == 1]), unname(colMeans(pr)), tolerance = 1e-10)
  ty <- cif_data(fit, type = "profile", times = tm, conf.int = FALSE)
  nd <- data.frame(x = mean(d$x), z = mean(d$z), o = mean(d$o), o1 = mean(d$o1))
  expect_equal(unname(ty$cif[ty$cause == 2]), unname(drop(predict(fit, nd, times = tm, cause = 2))), tolerance = 1e-10)
  expect_match(attr(ty, "description"), "offset at its sample mean")
  # a one-level stratum sends the curves through the general (refitted in R) path: the same numbers
  fs <- csc(Event(time, status) ~ x + z + strata(g1) + offset(o), d, ties = "breslow", cause_offset = list("1" = ~ o1))
  mg2 <- cif_data(fs, type = "marginal", times = tm, conf.int = FALSE)
  expect_equal(mg2$cif, mg$cif, tolerance = 1e-8)
  nd2 <- cbind(nd, g1 = "a")
  cd1 <- cif_data(fit, newdata = nd, times = tm, conf.int = FALSE)
  cd2 <- cif_data(fs, newdata = nd2, times = tm, conf.int = FALSE)
  expect_equal(cd2$cif, cd1$cif, tolerance = 1e-8)
})

test_that("cif_data(): bootstrap with offsets: identities and finite intervals", {
  d <- cif_off_data()
  nd <- data.frame(x = 0.2, z = 1, o = 0.1, o1 = 0.2)
  tm <- c(4, 10, 18)
  a <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow")
  b <- csc(Event(time, status) ~ x + z, d, ties = "breslow", cause_offset = list("1" = ~ o, "2" = ~ o))
  ca <- cif_data(a, newdata = nd, times = tm, B = 30, seed = 3, rng = "core")
  cb <- cif_data(b, newdata = nd, times = tm, B = 30, seed = 3, rng = "core")
  # a shared offset and the same offset given per cause are one model (the sum is formed in the core)
  expect_equal(ca$cif, cb$cif, tolerance = 1e-12)
  expect_equal(ca$se, cb$se, tolerance = 1e-12)
  expect_true(all(is.finite(ca$se)) && all(ca$se > 0))
  # an offset that is zero changes nothing
  z <- transform(d, zero = 0 * x)
  n0 <- csc(Event(time, status) ~ x + z, z, ties = "breslow")
  o0 <- csc(Event(time, status) ~ x + z + offset(zero), z, ties = "breslow")
  nd0 <- cbind(nd, zero = 0)
  c0 <- cif_data(n0, newdata = nd, times = tm, B = 30, seed = 3, rng = "core")
  c1 <- cif_data(o0, newdata = nd0, times = tm, B = 30, seed = 3, rng = "core")
  expect_equal(c1$cif, c0$cif, tolerance = 1e-12)
  expect_equal(c1$se, c0$se, tolerance = 1e-12)
  # models without covariates ignore the offset
  u0 <- cif_data(n0, type = "unadjusted", times = tm, B = 20, seed = 5, rng = "core")
  u1 <- cif_data(a, type = "unadjusted", times = tm, B = 20, seed = 5, rng = "core")
  expect_equal(u1$cif, u0$cif, tolerance = 1e-12)
  expect_equal(u1$se, u0$se, tolerance = 1e-12)
})

test_that("cif_data(): general (strata) bootstrap carries the offsets with their subjects", {
  d <- cif_off_data(n = 160)
  d$g <- rep(c("a", "b"), length.out = nrow(d))
  fs <- csc(Event(time, status) ~ x + z + strata(g) + offset(o), d, ties = "breslow", cause_offset = list("1" = ~ o1))
  nd <- data.frame(x = 0.2, z = 1, o = 0.1, o1 = 0.2, g = "a")
  cd <- cif_data(fs, newdata = nd, times = c(5, 12), B = 15, seed = 2, rng = "core")
  expect_true(all(is.finite(cd$cif)))
  expect_true(all(is.finite(cd$se)))
  expect_error(cif_data(fs, newdata = nd[c("x", "z", "o", "g")], times = 5, conf.int = FALSE), "o1")
  fit <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow")
  expect_no_error(cif_plot(fit, newdata = nd[c("x", "z", "o", "o1")], B = 10, seed = 1, rng = "core", risk.table = FALSE))
})
