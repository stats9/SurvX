# Stage S8 (R8b): conditional power, predictive power and stochastic curtailment (Jennison and Turnbull 2025, sec. 11.2-11.3).
# Independent checks: the book's example, the defining equations by numerical integration and a simulation of the canonical process.

skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
test_that("the example of sec. 11.2 is reproduced", {
  # final information 262.7 (events 4 * 262.7 with equal groups), half the information, estimate -0.1
  ef <- 4 * 262.7; ek <- ef / 2
  zk <- -0.1 * sqrt(ek / 4)
  r <- cond_power(zk, ek, ef, alpha = 0.025, sides = 1, hr = exp(-0.2))
  expect_equal(r$power_alternative, 0.05, tolerance = 0.1)         # "approximately 0.05"
  b <- curtail_bounds(ek, ef, alpha = 0.025, sides = 1, gamma = 0.8)
  expect_equal(b$z_reject, qnorm(0.975) * sqrt(2) + qnorm(0.8), tolerance = 1e-12)   # eq. 11.4 at I_k = I_K / 2
  expect_equal(attr(r, "information_final"), 262.7, tolerance = 1e-12)
})

test_that("conditional power equals the defining integral and the simulation", {
  ef <- 200; ek <- c(50, 120); z <- c(0.8, 2.3); th <- 0.15; q <- 0.5
  Ik <- ek * q * (1 - q); IK <- ef * q * (1 - q); crit <- qnorm(0.975)
  r <- cond_power(z, ek, ef, alpha = 0.05, sides = 2, hr = exp(-th))
  for (i in 1:2) {
    m <- z[i] * sqrt(Ik[i] / IK) + th * (IK - Ik[i]) / sqrt(IK); s <- sqrt(1 - Ik[i] / IK)
    f <- function(x) dnorm(x, m, s)
    ref <- integrate(f, crit, Inf)$value + integrate(f, -Inf, -crit)$value
    expect_equal(r$power_alternative[i], ref, tolerance = 1e-10)
  }
  set.seed(1)
  # simulate the process B(I) = theta I + W(I), Z = B / sqrt(I)
  i <- 2; n <- 2e5
  inc <- rnorm(n, th * (IK - Ik[i]), sqrt(IK - Ik[i]))
  zK <- (z[i] * sqrt(Ik[i]) + inc) / sqrt(IK)
  expect_lt(abs(mean(abs(zK) >= crit) - r$power_alternative[i]), 4 * sqrt(0.25 / n))
})

test_that("predictive power is the conditional power averaged over the flat-prior posterior", {
  ef <- 180; ek <- c(60, 100, 150); z <- c(-0.5, 1.4, 2.0); q <- 0.5
  Ik <- ek / 4; IK <- ef / 4; crit <- qnorm(1 - 0.05 / 2)
  for (sides in 1:2) {
    r <- cond_power(z, ek, ef, alpha = 0.05, sides = sides, type = "predictive")
    cr <- if (sides == 1) qnorm(1 - 0.05) else crit
    for (i in 1:3) {
      cp <- function(th) {
        d <- IK - Ik[i]
        pnorm((z[i] * sqrt(Ik[i]) - cr * sqrt(IK) + th * d) / sqrt(d)) +
          (sides == 2) * pnorm((-z[i] * sqrt(Ik[i]) - cr * sqrt(IK) - th * d) / sqrt(d))
      }
      ref <- integrate(function(th) cp(th) * dnorm(th, z[i] / sqrt(Ik[i]), 1 / sqrt(Ik[i])), -Inf, Inf, rel.tol = 1e-12)$value
      expect_equal(r$power[i], ref, tolerance = 1e-8)
    }
  }
})

test_that("the power at a curtailment boundary equals gamma", {
  ef <- 263; ev <- c(66, 131, 197); hr <- 0.7
  for (type in c("conditional", "predictive")) for (g in c(0.8, 0.9)) {
    b <- curtail_bounds(ev, ef, alpha = 0.05, sides = 1, hr = hr, type = type, gamma = g)
    pr <- cond_power(b$z_reject, ev, ef, alpha = 0.05, sides = 1, hr = hr, type = type)
    pa <- cond_power(b$z_accept, ev, ef, alpha = 0.05, sides = 1, hr = hr, type = type)
    if (type == "conditional") {
      expect_equal(pr$power_null, rep(g, 3), tolerance = 1e-10)
      expect_equal(pa$power_alternative, rep(1 - g, 3), tolerance = 1e-10)
    } else {
      expect_equal(pr$power, rep(g, 3), tolerance = 1e-10); expect_equal(pa$power, rep(1 - g, 3), tolerance = 1e-10)
    }
    expect_true(all(b$z_reject > b$z_accept))
    expect_equal(b$hr_reject, exp(-b$z_reject / sqrt(b$information)), tolerance = 1e-12)
  }
  # two-sided: reject boundary, |z| = boundary gives gamma; no accept column
  b2 <- curtail_bounds(ev, ef, alpha = 0.05, sides = 2, gamma = 0.8)
  expect_false("z_accept" %in% names(b2))
  expect_equal(cond_power(b2$z_reject, ev, ef, alpha = 0.05, sides = 2)$power_null, rep(0.8, 3), tolerance = 1e-9)
  expect_equal(cond_power(-b2$z_reject, ev, ef, alpha = 0.05, sides = 2)$power_null, rep(0.8, 3), tolerance = 1e-9)
})

test_that("Lan-Simon-Halperin bound on the type I error holds in simulation", {
  set.seed(7)
  ef <- 200; K <- 4; ev <- ef * (1:(K - 1)) / K; Ik <- ev / 4; IK <- ef / 4
  g <- 0.8; alpha <- 0.025
  b <- curtail_bounds(ev, ef, alpha = alpha * 2, sides = 1, gamma = g)$z_reject
  n <- 40000
  # process under H0
  w <- matrix(rnorm(n * K), n, K) * rep(sqrt(diff(c(0, Ik, IK))), each = n)
  B <- t(apply(w, 1, cumsum)); Z <- B / rep(sqrt(c(Ik, IK)), each = n)
  stopped <- rowSums(Z[, 1:(K - 1)] >= rep(b, each = n)) > 0
  rej <- stopped | Z[, K] >= qnorm(1 - alpha)
  expect_lt(mean(rej), alpha / g + 4 * sqrt(0.03 * 0.97 / n))
  expect_gt(mean(rej), alpha)
})

test_that("arguments are checked with clear messages", {
  expect_error(cond_power(1, 100, 100), "below 'events_final'")
  expect_error(cond_power(c(1, 2), c(10, 20, 30), 100), "one value or one per")
  expect_error(cond_power(NA, 10, 100), "finite")
  expect_error(cond_power(1, 10, 100, sides = 3), "1 or 2")
  expect_error(cond_power(1, 10, 100, alpha = 1.2), "between 0 and 1")
  expect_error(cond_power(1, 10, c(100, 200)), "one positive number")
  expect_error(cond_power(1, 10, 100, hr = c(0.5, 0.6)), "one number")
  expect_error(curtail_bounds(10, 100, gamma = 0.4), "between 0.5 and 1")
  expect_error(curtail_bounds(10, 100, gamma = 1), "between 0.5 and 1")
  expect_error(curtail_bounds(110, 100), "below 'events_final'")
  expect_error(cond_power(1, 10, 100, type = "x"), "type must be one of")
  # two-sided conditional boundary uses the null; accept columns absent without hr
  expect_false("z_accept" %in% names(curtail_bounds(10, 100, sides = 1)))
  expect_true("z_accept" %in% names(curtail_bounds(10, 100, sides = 1, type = "predictive")))
})

# ---- gs_monitor(): stage-wise p-value, confidence interval and median unbiased estimate (J&T 2025, sec. 9.4-9.6) ----
test_that("gs_monitor: stop at the first analysis is the closed form", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  I1 <- d@info[1]
  g <- gs_monitor(d, z = 4.0)
  expect_equal(g$decision, "reject (efficacy)")
  expect_equal(g$p_upper, 1 - pnorm(4.0), tolerance = 1e-9)
  expect_equal(g$p_two_sided, 2 * (1 - pnorm(4.0)), tolerance = 1e-9)
  expect_equal(g$hr_mle, exp(-4.0 / sqrt(I1)), tolerance = 1e-12)
  expect_equal(g$hr_median_unbiased, g$hr_mle, tolerance = 1e-7)
  expect_equal(g$hr_lower, exp(-(4.0 + qnorm(0.975)) / sqrt(I1)), tolerance = 1e-7)
  expect_equal(g$hr_upper, exp(-(4.0 - qnorm(0.975)) / sqrt(I1)), tolerance = 1e-7)
})

test_that("gs_monitor: limits satisfy the defining equation (nested integration, no grid)", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 2)
  b <- d@bounds$upper; I <- d@info
  upper_tail <- function(th, z) {
    dens1 <- function(u) dnorm(u - th * sqrt(I[1]))
    pass <- integrate(function(u) dens1(u), b[1], Inf, rel.tol = 1e-10)$value
    cont <- integrate(function(v) dens1(v) * pnorm((v * sqrt(I[1]) + th * (I[2] - I[1]) - z * sqrt(I[2])) / sqrt(I[2] - I[1])),
                      -Inf, b[1], rel.tol = 1e-10)$value
    pass + cont
  }
  z2 <- b[2] + 0.3
  g <- gs_monitor(d, z = c(0.5, z2), level = 0.9)
  expect_equal(g$decision, "final: rejected")
  expect_equal(upper_tail(-log(g$hr_upper), z2), 0.05, tolerance = 1e-7)           # theta = -log(hr); the upper hr limit is the lower theta limit L
  expect_equal(upper_tail(-log(g$hr_lower), z2), 0.95, tolerance = 1e-7)           # and the lower hr limit the upper theta limit U (lower tail 0.05)
  expect_equal(upper_tail(-log(g$hr_median_unbiased), z2), 0.5, tolerance = 1e-7)
  expect_lt(g$p_upper, d@settings$alpha / d@settings$sides + 1e-12)                # the p-value is below alpha exactly when the design rejects
  g0 <- gs_monitor(d, z = c(0.5, b[2] - 0.2))
  expect_equal(g0$decision, "final: not rejected")
  expect_gt(g0$p_upper, d@settings$alpha / d@settings$sides)
})

test_that("gs_monitor: continue, and refusals", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  g <- gs_monitor(d, z = 0.3)
  expect_equal(g$decision, "continue"); expect_true(is.na(g$p_upper))
  expect_error(gs_monitor(d, z = c(5, 2)), "should have stopped")
  expect_error(gs_monitor(d, z = rep(0.1, 4)), "more values")
  expect_error(gs_monitor(d, z = c(1, 1), events = c(60, 50)), "increasing")
  expect_error(gs_monitor(d, z = 1, level = 1.2), "level")
  expect_error(gs_monitor(1, z = 1), "gs_design")
  di <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3, futility = "inner_wedge")
  expect_error(gs_monitor(di, z = 0.1), "inner wedge")
})

# ---- gs_rci(): repeated confidence intervals and repeated p-values (J&T 2025, ch. 10) ----
test_that("gs_rci: critical values equal the boundaries of the design at its level", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 4)
  g <- gs_rci(d, z = c(0.5, 1, 1.5, 2))
  expect_equal(g$critical_value, d@bounds$upper, tolerance = 1e-7)
  expect_equal(g$hr_lower, exp(-(g$z + g$critical_value) / sqrt(g$information)), tolerance = 1e-12)
  expect_equal(g$hr_upper, exp(-(g$z - g$critical_value) / sqrt(g$information)), tolerance = 1e-12)
  # repeated p-value equals alpha at a boundary and the interval then has the null value as an end point
  gb <- gs_rci(d, z = c(0.1, 0.1, d@bounds$upper[3]))
  expect_equal(gb$p_repeated[3], 0.05, tolerance = 1e-6)
  expect_equal(gb$hr_upper[3], 1, tolerance = 1e-7)
})

test_that("gs_rci: widths reproduce Table 10.2 of J&T (2025)", {
  # parent tests with five equally spaced analyses, alpha = 0.05; ratio of the width to the unadjusted interval is c_k / z_{alpha/2}
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 5, boundary = "pocock")
  g <- gs_rci(d, z = rep(0, 5))
  expect_equal(g$critical_value / qnorm(0.975), rep(1.231, 5), tolerance = 1e-3)
  d2 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 5, boundary = "obf")
  g2 <- gs_rci(d2, z = rep(0, 5))
  expect_equal(g2$critical_value / qnorm(0.975), c(2.327, 1.646, 1.344, 1.164, 1.041), tolerance = 1e-3)
})

test_that("gs_rci: simultaneous coverage by simulation of the canonical process", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  set.seed(11); n <- 40000; I <- d@info; theta <- 0.2
  Y <- cbind(rnorm(n, theta * I[1], sqrt(I[1])), rnorm(n, theta * diff(I)[1], sqrt(diff(I)[1])), rnorm(n, theta * diff(I)[2], sqrt(diff(I)[2])))
  Z <- t(t(apply(Y, 1, cumsum)) ) ; Z <- t(Z) / rep(sqrt(I), each = n)
  c_k <- gs_rci(d, z = c(0, 0, 0))$critical_value
  est <- t(t(Z) / sqrt(I)); cover <- rowSums(abs(est - theta) * rep(sqrt(I), each = n) < rep(c_k, each = n)) == 3
  expect_equal(mean(cover), 0.95, tolerance = 4 * sqrt(0.05 * 0.95 / n))
})

test_that("gs_rci: observed events (spending design), refusals", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  g <- gs_rci(d, z = c(1, 2), events = c(100, 250))
  expect_equal(nrow(g), 2L); expect_true(all(g$critical_value > 1.9))
  dp <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3, boundary = "pocock")
  expect_error(gs_rci(dp, z = c(1, 2), events = c(100, 250)), "spending design")
  expect_error(gs_rci(gs_design(hr = 0.7, power = 0.9, sides = 1, k = 3), z = 1), "two-sided")
  expect_error(gs_rci(d, z = 1, level = 0.3), "level")
  expect_error(gs_rci(d, z = 1:4), "more values")
  expect_error(gs_rci(d, z = 1:2, events = c(100, 90)), "increasing")
  g3 <- gs_rci(d, z = c(1, 2), level = 0.9)
  expect_true(all(g3$critical_value < gs_rci(d, z = c(1, 2))$critical_value))
})

# ---- gs_monitor(): boundaries recomputed at the observed events (error spending approach) ----
test_that("gs_monitor: observed events recompute the boundaries (spending), equal gs_design at the observed fractions", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  pl <- d@table$events
  ev <- c(0.4, 0.75) * pl[3]
  ob <- SurvX:::.gs_observed_bounds(d, ev)
  d2 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, timing = c(ev / pl[3], 1))
  expect_equal(ob$upper, d2@table$z_efficacy, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(ob$upper, d@table$z_efficacy, tolerance = 1e-6)))
  g <- gs_monitor(d, z = c(0.5, 3.1), events = ev)
  expect_equal(g$information, ev[2] / 4, tolerance = 1e-12)
  expect_true(g$p_two_sided < 0.05)
  # planned events (also written as observed) give the planned boundaries and the same answer as events = NULL
  g0 <- gs_monitor(d, z = c(0.5, 3.1)); g1 <- gs_monitor(d, z = c(0.5, 3.1), events = pl[1:2])
  expect_equal(g0, g1)
  ob0 <- SurvX:::.gs_observed_bounds(d, pl[1:2] * (1 + 1e-9))
  expect_equal(ob0$upper, d@table$z_efficacy, tolerance = 1e-6)
  # a final analysis at more events than planned spends the remaining error
  ob3 <- SurvX:::.gs_observed_bounds(d, c(pl[1:2], pl[3] * 1.1))
  expect_equal(sum(SurvX:::.gs_probs(ob3$info, rep(-Inf, 3), ob3$upper, 0)$upper) * 2, 0.05, tolerance = 1e-6)
})
test_that("gs_monitor: observed events with futility satisfy the spending equations; refusals", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, futility = "non_binding")
  pl <- d@table$events
  o <- SurvX:::.gs_observed_bounds(d, pl[1:2] * c(0.95, 1.04))
  s <- d@settings; fr <- o$info / d@info[3]; fr[3] <- 1
  cb <- SurvX:::.gs_spend(SurvX:::.gs_families[[s$futility_spending]], s$futility_par, 1 - s$power, fr)
  p1 <- SurvX:::.gs_probs(o$info, o$lower, o$upper, log(1 / s$hr))
  expect_equal(cumsum(p1$lower)[1:2], cb[1:2], tolerance = 1e-8)
  expect_s3_class(gs_monitor(d, z = c(0.2, 0.6), events = pl[1:2] * c(0.95, 1.04)), "data.frame")
  dh <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3, boundary = "pocock")
  expect_error(gs_monitor(dh, z = 0.3, events = dh@table$events[1] * 0.9), "fixed boundary family")
  expect_error(gs_monitor(d, z = c(0.2, 0.6), events = pl[1:2] * c(1.3, 1.6)), "below the planned")
  expect_error(gs_monitor(d, z = c(0.2, 0.6), events = pl[1:2] * c(2.1, 0.95)), "increasing")
  expect_error(gs_monitor(d, z = c(0.2, 0.6), events = pl[1] * 0.9), "one value per statistic")
})

# ---- monitor_plot(): figures of gs_rci() and curtail_bounds() (project rule 15), both engines ----
test_that("monitor_plot draws every kind in both engines; texts editable; refusals", {
  skip_if_not_installed("ggplot2")
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  r <- gs_rci(d, z = c(0.8, 1.9, 2.4))
  c1 <- curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
  c2 <- curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 2)
  c3 <- curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1, type = "predictive")
  for (x in list(r, c1, c2, c3)) {
    pdf(NULL); expect_no_error(monitor_plot(x)); dev.off()
    g <- monitor_plot(x, "ggplot2"); expect_s3_class(g, "ggplot")
    expect_no_error(ggplot2::ggplot_build(g))
    g2 <- monitor_plot(x, "ggplot2", title = "T", subtitle = NULL, xlab = "X", ylab = NULL)
    expect_equal(g2$labels$title, "T"); expect_null(g2$labels$subtitle); expect_equal(g2$labels$x, "X")
    pdf(NULL); expect_no_error(monitor_plot(x, title = NULL, subtitle = "s", xlab = NULL, ylab = "y")); dev.off()
  }
  expect_error(monitor_plot(data.frame(a = 1)), "gs_derived[(][)] or cond_power")
  expect_error(monitor_plot(1), "gs_derived[(][)] or cond_power")
})

# ---- gs_derived(): derived tests from repeated confidence intervals (J&T 2025, sec. 10.3) ----
# Independent implementation of the decision rules from the critical values of the parent test; error rates by simulation of the
# canonical process Z_k = S_k / sqrt(I_k) with independent increments.
.indep_derived <- function(zm, info, crit_a, crit_b, type, lo_h, hi_h, procedure = 2L, crit_c = NULL) {
  K <- length(info); n <- nrow(zm); out <- rep("continue", n)
  th <- sweep(zm, 2, sqrt(info), "/"); se <- 1 / sqrt(info)
  ci <- function(crit) list(lo = th - rep(crit * se, each = n), up = th + rep(crit * se, each = n))   # limits for theta
  A <- ci(crit_a); B <- ci(crit_b)
  dl <- -log(lo_h)
  for (i in seq_len(n)) for (k in seq_len(K)) {
    if (type == "one_sided") { rej <- A$lo[i, k] > 0; acc <- B$up[i, k] < dl }
    if (type == "two_sided" && procedure == 2L) { rej <- A$lo[i, k] > 0 || A$up[i, k] < 0; acc <- B$lo[i, k] > -dl && B$up[i, k] < dl }
    if (type == "two_sided" && procedure == 1L) { rej <- A$lo[i, k] > dl || A$up[i, k] < -dl; acc <- A$lo[i, k] > -dl && A$up[i, k] < dl }
    if (type == "equivalence") {
      ins <- A$lo[i, k] > -dl && A$up[i, k] < dl
      rej <- if (procedure == 1L) (A$lo[i, k] > dl || A$up[i, k] < -dl) else (B$lo[i, k] > 0 || B$up[i, k] < 0)
      d <- if (ins) "declare equivalence" else if (rej || k == K) "reject equivalence" else "continue"
    } else d <- if (rej) "reject H0" else if (acc || k == K) "accept H0" else "continue"
    if (d != "continue") { out[i] <- d; break }
  }
  out
}

test_that("gs_derived agrees with an independent implementation of the rules", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  info <- d@info; set.seed(11)
  crit <- function(l) gs_rci(d, rep(0, 3), level = l)$critical_value
  zm <- t(replicate(60, { inc <- rnorm(3, 0.35 * diff(c(0, info)), sqrt(diff(c(0, info)))); cumsum(inc) / sqrt(info) }))
  cases <- list(list("one_sided", crit(0.95), crit(0.8), list(hr = 0.7, alpha = 0.025, beta = 0.1)),
                list("two_sided", crit(0.95), crit(0.8), list(hr = 0.7, beta = 0.1)),
                list("two_sided", crit(0.95), crit(0.95), list(hr = 0.7, procedure = 1L)),
                list("equivalence", crit(0.9), crit(0.9), list(margin = 1.3, alpha = 0.05, beta = 0.1, procedure = 1L)),
                list("equivalence", crit(0.9), crit(0.9), list(margin = 1.3, alpha = 0.05, beta = 0.1, procedure = 2L)))
  # equivalence procedure 2 uses the interval of level 1 - beta for rejection
  cases[[5]][[3]] <- crit(0.9)
  for (cs in cases) {
    a <- cs[[2]]; b <- cs[[3]]
    lo_h <- if (cs[[1]] == "equivalence") 1 / cs[[4]]$margin else cs[[4]]$hr
    hi_h <- 1 / lo_h
    ref <- .indep_derived(zm, info, a, b, cs[[1]], lo_h, hi_h, if (is.null(cs[[4]]$procedure)) 2L else cs[[4]]$procedure)
    got <- vapply(seq_len(nrow(zm)), function(i) attr(do.call(gs_derived, c(list(d, zm[i, ], type = cs[[1]]), cs[[4]])), "decision"), "")
    expect_identical(got, ref)
  }
})

test_that("derived one-sided test: Pocock parent reproduces R = 1.52 of Table 10.3, errors below nominal", {
  dp <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 5, boundary = "pocock")
  cK <- gs_rci(dp, rep(0, 5), level = 0.95)$critical_value
  expect_equal((cK[5] / qnorm(0.975))^2, 1.52, tolerance = 5e-3)
  info <- dp@info; K <- 5; delta <- 2 * cK[5] / sqrt(info[K])   # final interval width equals delta
  set.seed(5); n <- 20000
  path <- function(theta) { inc <- matrix(rnorm(n * K, rep(theta * diff(c(0, info)), each = n), rep(sqrt(diff(c(0, info))), each = n)), n)
                            t(apply(inc, 1, cumsum)) / rep(sqrt(info), each = n) }
  decide <- function(zm) { th <- zm / rep(sqrt(info), each = n); w <- rep(cK / sqrt(info), each = n)
    rej <- (th - w) > 0; acc <- (th + w) < delta
    first <- apply(rej | acc | cbind(matrix(FALSE, n, K - 1), TRUE), 1, which.max)
    r <- rej[cbind(seq_len(n), first)]; r }
  t1 <- mean(decide(path(0))); t2 <- 1 - mean(decide(path(delta)))
  expect_lt(t1, 0.025 + 3 * sqrt(0.025 * 0.975 / n)); expect_gt(t1, 0.015)      # conservative: 0.0227 in the book
  expect_lt(t2, 0.025 + 3 * sqrt(0.025 * 0.975 / n)); expect_gt(t2, 0.015)
  expect_equal(t1, 0.0227, tolerance = 0.15)
  # the same decisions through the function on a subset of paths
  zall <- path(delta); zm <- zall[1:40, ]
  fn <- vapply(1:40, function(i) attr(gs_derived(dp, zm[i, ], type = "one_sided", hr = exp(-delta), alpha = 0.025, beta = 0.025), "decision") == "reject H0", NA)
  expect_identical(fn, unname(decide(zall)[1:40]))
})

test_that("gs_derived: messages and stopping behaviour", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  expect_error(gs_derived(d, 1, type = "one_sided", hr = 1.2, alpha = 0.025, beta = 0.1), "hr")
  expect_error(gs_derived(d, 1, type = "equivalence", margin = 0.9, alpha = 0.05, beta = 0.1), "margin")
  expect_error(gs_derived(d, 1, type = "one_sided", hr = 0.7, alpha = 0.7, beta = 0.1), "alpha")
  expect_error(gs_derived(d, 1, type = "one_sided", hr = 0.7, alpha = 0.025), "beta")
  expect_error(gs_derived("a", 1, hr = 0.7, alpha = 0.025, beta = 0.1), "design")
  r <- gs_derived(d, c(5, 0, 0), type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1)
  expect_identical(attr(r, "decision"), "reject H0"); expect_identical(attr(r, "stopped_at"), 1L)
  expect_identical(r$decision[2:3], c("(after stop)", "(after stop)"))
  # wide final intervals give acceptance / rejection of equivalence at the last analysis
  r2 <- gs_derived(d, c(0, 0, 0), type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1)
  expect_identical(attr(r2, "decision"), "accept H0")
  r3 <- gs_derived(d, c(0, 0, 0), type = "equivalence", margin = 1.05, alpha = 0.05, beta = 0.1)
  expect_identical(attr(r3, "decision"), "reject equivalence")
})

test_that("monitor_plot draws gs_derived results in both engines; information of eq. 10.16", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  rs <- list(gs_derived(d, c(1.0, 1.8), type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1),
             gs_derived(d, c(0.2, 0.3, 0.1), type = "two_sided", hr = 0.7, beta = 0.1),
             gs_derived(d, c(1.0, 3.5), type = "two_sided", hr = 0.7, procedure = 1),
             gs_derived(d, c(0.2, 0.3, 0.1), type = "equivalence", margin = 1.3, alpha = 0.05, beta = 0.1, procedure = 1),
             gs_derived(d, c(0.2, 0.3, 0.1), type = "equivalence", margin = 1.3, alpha = 0.05, beta = 0.1, procedure = 2))
  for (x in rs) {
    pdf(NULL); expect_no_error(monitor_plot(x)); dev.off()
    expect_s3_class(monitor_plot(x, "ggplot2"), "ggplot")
    g2 <- monitor_plot(x, "ggplot2", title = "T", subtitle = NULL, xlab = "X", ylab = NULL)
    expect_identical(g2$labels$title, "T"); expect_null(g2$labels$subtitle)
  }
  # eq. 10.16 (information form): half-widths of the two final intervals add up to delta
  nd <- attr(rs[[1]], "information_needed")
  cK <- function(l) gs_rci(d, rep(0, 3), level = l)$critical_value[3]
  expect_equal((cK(0.95) + cK(0.8)) / sqrt(nd[["information"]]), -log(0.7), tolerance = 1e-10)
  expect_equal(nd[["events"]], nd[["information"]] * 4, tolerance = 1e-10)
  expect_null(attr(rs[[3]], "information_needed"))
})

test_that("monitor_plot draws cond_power results (conditional and predictive) in both engines", {
  cp <- cond_power(z = c(-0.5, 0.4, 1.1), events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
  pp <- cond_power(z = 1.2, events = 131, events_final = 263, type = "predictive")
  for (x in list(cp, pp)) {
    pdf(NULL); expect_no_error(monitor_plot(x)); dev.off()
    g <- monitor_plot(x, "ggplot2"); expect_s3_class(g, "ggplot")
    expect_identical(monitor_plot(x, "ggplot2", title = "T")$labels$title, "T")
    pdf(NULL); expect_no_error(monitor_plot(x, title = NULL, subtitle = NULL, xlab = "e", ylab = NULL)); dev.off()
  }
})

# Rule 13: the functions of the analysis of a running trial with the objects they do not apply to (message names the object and what to use).
test_that("analysis functions refuse objects that are not group-sequential designs, with a clear message", {
  fx <- sample_size_surv(hr = 0.7, power = 0.9, alpha = 0.05)
  pw <- power_surv(hr = 0.7, events = 200)
  d1 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.025, sides = 1, k = 3)
  for (obj in list(fx, pw, 1, NULL, "a", data.frame(a = 1))) {
    expect_error(gs_rci(obj, z = 1), "gs_design")
    expect_error(gs_monitor(obj, z = 1), "gs_design")
    expect_error(gs_derived(obj, z = 1, type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1), "gs_design")
  }
  # a one-sided design is not a parent test for repeated intervals or derived tests
  expect_error(gs_rci(d1, z = 1), "two-sided")
  expect_error(gs_derived(d1, z = 1, type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1), "two-sided")
  # the plot function refuses other objects
  for (obj in list(fx, pw, d1, lm(1 ~ 1)))  expect_error(monitor_plot(obj), "gs_rci")
  # cond_power / curtail_bounds are about a fixed reference test: inconsistent inputs stop
  expect_error(cond_power(z = 1, events = 300, events_final = 263), "below")
})

test_that("gs_monitor: last analysis of a two-sided design, both tails", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 2)
  b <- d@bounds$upper; I <- d@info
  upper_tail <- function(th, z) {                       # stage-wise upper tail with the continuation region (-b1, b1), no grid
    dens1 <- function(u) dnorm(u - th * sqrt(I[1]))
    pass <- integrate(dens1, b[1], Inf, rel.tol = 1e-10)$value
    cont <- integrate(function(v) dens1(v) * pnorm((v * sqrt(I[1]) + th * (I[2] - I[1]) - z * sqrt(I[2])) / sqrt(I[2] - I[1])),
                      -b[1], b[1], rel.tol = 1e-10)$value
    pass + cont
  }
  z2 <- b[2] + 0.3
  g <- gs_monitor(d, z = c(0.5, z2))
  expect_equal(g$decision, "final: rejected")
  expect_equal(upper_tail(0, z2), g$p_upper, tolerance = 1e-7)
  expect_equal(upper_tail(-log(g$hr_upper), z2), 0.025, tolerance = 1e-7)
  expect_equal(upper_tail(-log(g$hr_lower), z2), 0.975, tolerance = 1e-7)
  expect_equal(upper_tail(-log(g$hr_median_unbiased), z2), 0.5, tolerance = 1e-7)
  m <- gs_monitor(d, z = -c(0.5, z2))                   # mirrored path: the tails exchange and the hazard ratios are reciprocals
  expect_equal(m$decision, "final: rejected")
  expect_equal(c(m$p_lower, m$p_upper), c(g$p_upper, g$p_lower), tolerance = 1e-9)
  expect_equal(c(m$hr_lower, m$hr_upper, m$hr_median_unbiased), 1 / c(g$hr_upper, g$hr_lower, g$hr_median_unbiased), tolerance = 1e-7)
  expect_equal(gs_monitor(d, z = c(0.5, 0.4))$decision, "final: not rejected")
})

test_that("non-inferiority: gs_monitor and adaptive_crp are on the hazard-ratio scale", {
  d <- gs_design(hr = 1, margin = 1.3, sides = 1, alpha = 0.025)
  g <- gs_monitor(d, z = 4)
  expect_equal(g$hr_mle, 1.3 * exp(-4 / sqrt(d@info[1])), tolerance = 1e-12)
  expect_equal(g$hr_lower, 1.3 * exp(-(4 + qnorm(0.975)) / sqrt(d@info[1])), tolerance = 1e-7)
  expect_equal(g$hr_upper, 1.3 * exp(-(4 - qnorm(0.975)) / sqrt(d@info[1])), tolerance = 1e-7)
  s <- gs_design(hr = 1 / 1.3, sides = 1, alpha = 0.025)            # the same drift as a superiority design
  expect_equal(adaptive_crp(d, z = 1.2)$reject, adaptive_crp(s, z = 1.2)$reject, tolerance = 1e-10)
  expect_equal(adaptive_crp(d, z = 1.2)$hr, 1.3)
  expect_equal(adaptive_crp(d, z = 1.2, hr = 1)$reject, adaptive_crp(s, z = 1.2, hr = 1 / 1.3)$reject, tolerance = 1e-10)
})

test_that("non-binding futility: size under the null hypothesis follows the rule, as in gsDesign", {
  d <- gs_design(hr = 0.7, sides = 1, alpha = 0.025, futility = "non_binding")
  b <- d@bounds; I <- d@info[1:2]
  stop1 <- pnorm(b$lower[1]) + pnorm(b$upper[1], lower.tail = FALSE)
  expect_equal(d@result$stop_h0[1], stop1, tolerance = 1e-8)
  cd <- SurvX:::.gs_cross_data(d); h0 <- cd[cd$scenario == "Null hypothesis", ]
  expect_equal(h0$prob[h0$rule == "Futility"][1], pnorm(b$lower[1]), tolerance = 1e-8)
  expect_equal(sum(h0$prob), 1, tolerance = 1e-6)
  expect_equal(d@table$cum_alpha[3], 0.025, tolerance = 1e-8)       # the type I error still ignores the rule
  skip_if_not_installed("gsDesign")
  x <- gsDesign::gsDesign(k = 3, test.type = 4, alpha = 0.025, beta = 0.1, sfu = gsDesign::sfLDOF, sfl = gsDesign::sfHSD, sflpar = -2)
  expect_equal(d@result$expected_h0[["events"]] / d@result$events_final, x$en[1] / x$n.I[3], tolerance = 1e-4)
})

test_that("arguments of another type or procedure are refused and the final events are kept", {
  d <- gs_design(hr = 0.7, k = 3)
  g <- function(...) gs_derived(d, z = 1, ...)
  expect_error(g(hr = 0.7, alpha = 0.02, beta = 0.1, margin = 1.3), "'margin' has no meaning with type = \"one_sided\"")
  expect_error(g(type = "two_sided", hr = 0.7, alpha = 0.02, beta = 0.1), "'alpha' has no meaning")
  expect_error(g(type = "two_sided", hr = 0.7, beta = 0.1, procedure = 1), "'beta' has no meaning")
  expect_error(g(type = "equivalence", hr = 0.7, margin = 1.3, alpha = 0.05), "'hr' has no meaning")
  expect_error(g(type = "two_sided", hr = 0.7, beta = 0.1, procedure = 1:2), "procedure.* must be")
  x <- cond_power(z = 1.2, events = 100, events_final = 200, type = "predictive")
  expect_equal(attr(x, "events_final"), 200)
  skip_if_not_installed("ggplot2")
  expect_match(monitor_plot(x, engine = "ggplot2")$labels$title, "Predictive power")
})

test_that("the base figures of the monitoring and adaptive functions return their input invisibly", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  r <- gs_rci(gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3), z = c(0.8, 1.9))
  expect_invisible(monitor_plot(r))
  expect_invisible(adaptive_plot(adaptive_logrank(c(1.1, 2.4), c(60, 160), design = adaptive_design("inverse_normal", alpha = 0.025, futility = 1))))
})
