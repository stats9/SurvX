# offset() and cause_offset in csc() (ADR-011, plan R3). Oracle: one survival::coxph per cause with the offset of that cause
# (shared + cause-specific) and survfit(newdata); identities need no oracle.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

csc_offset_data <- function(n = 260, seed = 21) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(letters[1:3], n, TRUE), o = rnorm(n, 0, 0.4),
                  o1 = runif(n, -0.4, 0.4), o2 = rnorm(n, 0, 0.3), w = runif(n, 0.5, 2))
  t1 <- rexp(n, 0.08 * exp(0.5 * d$x + d$o + d$o1)); t2 <- rexp(n, 0.06 * exp(-0.4 * d$z + d$o + log(d$w) * 0.5))
  cs <- runif(n, 0, 25)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$time <- round(d$time, 1) + 0.1                                  # rounded: ties
  d$entry <- ifelse(runif(n) < 0.5, runif(n, 0, 0.3) * d$time, 0)
  d
}

# cumulative incidence of cause k from per-cause coxph fits (Breslow), exponential survival exp(-sum H): the oracle
csc_oracle_cif <- function(fits, nd, times, k) {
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
  sapply(seq_along(times), function(j) if (idx[j] == 0L) rep(0, ncol(F)) else F[idx[j], ])      # rows x times
}

# the same, row by row (needed with strata: survfit then returns the curve of the stratum of each row)
csc_oracle_cif_rows <- function(fits, nd, times, k)
  do.call(rbind, lapply(seq_len(nrow(nd)), function(i) csc_oracle_cif(fits, nd[i, , drop = FALSE], times, k)))

test_that("csc(): shared offset() and cause_offset agree with one coxph per cause", {
  skip_if_not_installed("survival")
  d <- csc_offset_data()
  a <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow",
           cause_offset = list("1" = ~ o1, "2" = ~ log(w)))
  b1 <- survival::coxph(Surv(time, status == 1) ~ x + z + offset(o + o1), d, ties = "breslow")
  b2 <- survival::coxph(Surv(time, status == 2) ~ x + z + offset(o + log(w)), d, ties = "breslow")
  expect_equal(unname(coef(a)[[1]]), unname(coef(b1)), tolerance = 1e-7)
  expect_equal(unname(coef(a)[[2]]), unname(coef(b2)), tolerance = 1e-7)
  expect_equal(unname(vcov(a)[[1]]), unname(vcov(b1)), tolerance = 1e-7)
  expect_equal(unname(vcov(a)[[2]]), unname(vcov(b2)), tolerance = 1e-7)
  r <- residuals(a, "martingale")
  expect_equal(as.double(r[[1]]), as.double(residuals(b1, "martingale")), tolerance = 1e-6)
  expect_equal(as.double(r[[2]]), as.double(residuals(b2, "martingale")), tolerance = 1e-6)
  # only a shared offset, only a cause offset, and a cause that has none
  a1 <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow")
  c1 <- survival::coxph(Surv(time, status == 2) ~ x + z + offset(o), d, ties = "breslow")
  expect_equal(unname(coef(a1)[[2]]), unname(coef(c1)), tolerance = 1e-7)
  a2 <- csc(Event(time, status) ~ x + z, d, ties = "breslow", cause_offset = list("2" = ~ o2))
  e1 <- survival::coxph(Surv(time, status == 1) ~ x + z, d, ties = "breslow")
  e2 <- survival::coxph(Surv(time, status == 2) ~ x + z + offset(o2), d, ties = "breslow")
  expect_equal(unname(coef(a2)[[1]]), unname(coef(e1)), tolerance = 1e-7)
  expect_equal(unname(coef(a2)[[2]]), unname(coef(e2)), tolerance = 1e-7)
})

test_that("csc(): robust variance, strata and delayed entry with offsets agree with coxph", {
  skip_if_not_installed("survival")
  d <- csc_offset_data()
  a <- csc(Event(time, status, entry = entry) ~ x + z + strata(g) + offset(o), d, ties = "efron", robust = TRUE,
           cause_offset = list("1" = ~ o1))
  b1 <- survival::coxph(Surv(entry, time, status == 1) ~ x + z + strata(g) + offset(o + o1), d, ties = "efron", robust = TRUE, id = seq_len(nrow(d)))
  b2 <- survival::coxph(Surv(entry, time, status == 2) ~ x + z + strata(g) + offset(o), d, ties = "efron", robust = TRUE, id = seq_len(nrow(d)))
  expect_equal(unname(coef(a)[[1]]), unname(coef(b1)), tolerance = 1e-7)
  expect_equal(unname(coef(a)[[2]]), unname(coef(b2)), tolerance = 1e-7)
  expect_equal(unname(vcov(a)[[1]]), unname(vcov(b1)), tolerance = 1e-7)
  expect_equal(unname(vcov(a)[[2]]), unname(vcov(b2)), tolerance = 1e-7)
})

test_that("csc(): predict() carries the offsets (core path and the strata/entry path)", {
  skip_if_not_installed("survival")
  d <- csc_offset_data()
  nd <- d[c(3, 10, 40, 77), ]; tt <- c(1, 4, 9, 15)
  a <- csc(Event(time, status) ~ x + z + offset(o), d, ties = "breslow", product_limit = FALSE, cause_offset = list("1" = ~ o1, "2" = ~ log(w)))
  fits <- list(survival::coxph(Surv(time, status == 1) ~ x + z + offset(o + o1), d, ties = "breslow"),
               survival::coxph(Surv(time, status == 2) ~ x + z + offset(o + log(w)), d, ties = "breslow"))
  for (k in 1:2) expect_equal(unname(predict(a, nd, times = tt, cause = k)), csc_oracle_cif(fits, nd, tt, k), tolerance = 1e-7)
  # the subjects of the fit
  expect_equal(unname(predict(a, NULL, times = tt, cause = 1L)), unname(predict(a, d, times = tt, cause = 1L)), tolerance = 1e-12)
  # strata: the general path, one coxph per cause with strata
  s <- csc(Event(time, status) ~ x + z + strata(g) + offset(o), d, ties = "breslow", product_limit = FALSE, cause_offset = list("1" = ~ o1))
  fs <- list(survival::coxph(Surv(time, status == 1) ~ x + z + strata(g) + offset(o + o1), d, ties = "breslow"),
             survival::coxph(Surv(time, status == 2) ~ x + z + strata(g) + offset(o), d, ties = "breslow"))
  for (k in 1:2) expect_equal(unname(predict(s, nd, times = tt, cause = k)), unname(csc_oracle_cif_rows(fs, nd, tt, k)), tolerance = 1e-7)
  # P1: every offset variable must be in newdata, never a silent 0
  expect_error(predict(a, nd[, c("x", "z", "o", "w")], times = tt, cause = 1L), "o1")
  expect_error(predict(a, nd[, c("x", "z", "o1", "w")], times = tt, cause = 1L), "'o'")
})

test_that("csc(): an offset of 0 is bit-identical; shared equals the same values as cause offsets", {
  d <- csc_offset_data(); d$zero <- 0
  a0 <- csc(Event(time, status) ~ x + z, d)
  a1 <- csc(Event(time, status) ~ x + z + offset(zero), d, cause_offset = list("1" = ~ zero, "2" = ~ zero))
  for (k in 1:2) { expect_identical(coef(a0)[[k]], coef(a1)[[k]]); expect_identical(vcov(a0)[[k]], vcov(a1)[[k]]) }
  expect_identical(predict(a0, d[1:5, ], times = c(2, 6), cause = 1L), predict(a1, d[1:5, ], times = c(2, 6), cause = 1L))
  s <- csc(Event(time, status) ~ x + z + offset(o), d)
  p <- csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = ~ o, "2" = ~ o))
  for (k in 1:2) expect_equal(coef(s)[[k]], coef(p)[[k]], tolerance = 1e-12)
  expect_equal(predict(s, d[1:5, ], times = c(2, 6), cause = 2L), predict(p, d[1:5, ], times = c(2, 6), cause = 2L), tolerance = 1e-12)
})

test_that("csc(): ph_test() and residuals() carry the offsets; invalid cause_offset and unsupported uses are refused", {
  d <- csc_offset_data()
  a <- csc(Event(time, status) ~ x + z + offset(o), d, cause_offset = list("1" = ~ o1))
  d$s1 <- as.integer(d$status == 1)
  ph_csc <- ph_test(a)@tests[[1]]$table
  ph_cox <- ph_test(cox(Event(time, s1) ~ x + z + offset(o + o1), d))@tests[[1]]$table
  expect_equal(ph_csc$chisq, ph_cox$chisq, tolerance = 1e-9)
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = ~ o1), "named list")
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = list("3" = ~ o1)), "causes")
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = ~ o1, "1" = ~ o2)), "twice")
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = "o1")), "one-sided")
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = ~ nope)))
  d$bad <- d$o1; d$bad[4] <- NA
  expect_error(csc(Event(time, status) ~ x + z, d, cause_offset = list("1" = ~ bad)), "non-finite")
  # parametric baselines take offset() and cause_offset too (ADR-026 addendum; test-csc-par-offset.R)
  expect_no_error(csc(Event(time, status) ~ x + z, d, baseline = "weibull", cause_offset = list("1" = ~ o1)))
  expect_no_error(csc(Event(time, status) ~ x + z + offset(o), d, baseline = "weibull"))
  expect_no_error(suppressWarnings(cif_data(a, newdata = d[1:2, ], times = c(2, 5), conf.int = FALSE)))   # supported since R3 (test-cif-offset.R)
})

test_that("csc predictions at given times are the curve at those times, for any order and any number of rows", {
  d <- sim_cr(600, seed = 31); d$g <- rep(1:2, length.out = nrow(d))
  for (fit in list(csc(Event(time, status) ~ x + z, d), csc(Event(time, status) ~ x + z + strata(g), d))) {
    times <- c(1, 1e-9, 0.5, 0.5, 1e9, 0.2)
    all <- predict(fit, d[1:20, ], times = times, cause = 1)
    for (j in seq_along(times)) expect_identical(unname(all[, j]), unname(predict(fit, d[1:20, ], times = times[j], cause = 1)[, 1L]))
    expect_identical(unname(all[, 2L]), numeric(20))
    # more rows than one block of the stratified path: the same values as row by row in smaller calls
    many <- d[rep(seq_len(nrow(d)), 12L), ]
    expect_identical(unname(predict(fit, many, times = 1, cause = 2)), unname(predict(fit, d, times = 1, cause = 2)[rep(seq_len(nrow(d)), 12L), , drop = FALSE]))
  }
})
