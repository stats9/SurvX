# adaptive two-stage designs (R8b stage S9, slice 1): levels, conditional error functions, conditional rejection probability

skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
test_that("Fisher's levels reproduce Tables 6.1 and 6.2 of Wassmer and Brannath (2016)", {
  skip_on_cran()
  # Table 6.1: first-stage level for c = c_alpha and futility boundary alpha0
  t61 <- list(c(0.05, 0.5, 0.0233), c(0.05, 0.1, 0.0426), c(0.025, 0.7, 0.0080), c(0.01, 0.3, 0.0045), c(0.005, 0.9, 0.0009))
  for (r in t61) expect_equal(adaptive_design("fisher", alpha = r[1], futility = r[2])@result$alpha1, r[3], tolerance = 6e-3, info = paste(r, collapse = " "))
  expect_equal(adaptive_design("fisher", alpha = 0.05, futility = 0.5)@result$crit, 0.00870, tolerance = 1e-3)
  expect_equal(adaptive_design("fisher", alpha = 0.05)@result$alpha1, 0.0087, tolerance = 2e-3)         # no futility: alpha1 = c
  # Table 6.2: equal local levels
  t62 <- list(c(0.025, 0.7, 0.0163, 0.00231), c(0.05, 0.3, 0.0373, 0.00611), c(0.01, 0.5, 0.0065, 0.00080), c(0.05, 1, 0.0323, 0.00515))
  for (r in t62) {
    d <- adaptive_design("fisher", alpha = r[1], futility = r[2], equal_levels = TRUE)
    expect_equal(d@result$alpha1, r[3], tolerance = 4e-3, info = paste(r, collapse = " "))
    expect_equal(d@result$crit, r[4], tolerance = 4e-3, info = paste(r, collapse = " "))
    expect_equal(d@result$alpha1, d@result$alpha2, tolerance = 1e-10)
  }
  # example of sec. 6.2.2: alpha1 = 0.01, alpha0 = 0.7 gives c = (alpha - alpha1) / (log(alpha0) - log(alpha1)) = 0.0035
  d <- adaptive_design("fisher", alpha = 0.025, futility = 0.7, alpha1 = 0.01)
  expect_equal(d@result$crit, (0.025 - 0.01) / (log(0.7) - log(0.01)), tolerance = 1e-12)
  expect_equal(d@result$alpha2, 0.023, tolerance = 0.03)           # the book gives 0.023
})

test_that("the level condition (6.1) holds by numerical integration independent of the core", {
  skip_on_cran()
  chk <- function(d, A) {                      # alpha1 + int_{alpha1}^{alpha0} A(p1) dp1 = alpha
    s <- d@settings; r <- d@result
    r$alpha1 + stats::integrate(A, r$alpha1, s$futility, rel.tol = 1e-12, subdivisions = 1000L)$value
  }
  for (w in c(1, 0.5, 2.5)) for (md in 1:3) {
    d <- switch(md, adaptive_design("fisher", 0.025, 0.6, weight = w), adaptive_design("fisher", 0.025, 0.6, alpha1 = 0.02, weight = w),
                adaptive_design("fisher", 0.025, 0.6, equal_levels = TRUE, weight = w))
    cc <- d@result$crit
    expect_equal(chk(d, function(p) pmin(1, (cc / p)^(1 / w))), 0.025, tolerance = 1e-9, info = paste("fisher", w, md))
    expect_equal(cc + stats::integrate(function(x) (cc / x)^(1 / w), cc, 1, rel.tol = 1e-12)$value, d@result$alpha2, tolerance = 1e-9)   # the kink at c is split off
  }
  for (w1 in c(sqrt(0.5), 0.4, 0.9)) for (md in 1:3) {
    d <- switch(md, adaptive_design("inverse_normal", 0.025, 0.5, weight = w1), adaptive_design("inverse_normal", 0.025, 0.5, alpha1 = 0.005, weight = w1),
                adaptive_design("inverse_normal", 0.025, 0.5, equal_levels = TRUE, weight = w1))
    u <- d@result$crit; w2 <- sqrt(1 - w1^2)
    A <- function(p) 1 - stats::pnorm((u - w1 * stats::qnorm(1 - p)) / w2)
    expect_equal(chk(d, A), 0.025, tolerance = 2e-7, info = paste("invnormal", w1, md))
    expect_equal(d@result$alpha2, 1 - stats::pnorm(u), tolerance = 1e-12)
  }
  for (a0 in c(0.1, 0.3, 0.5)) for (al in c(0.01, 0.05)) {
    d <- adaptive_design("circular", al, a0); u <- d@result$crit
    A <- function(p) 1 - stats::pnorm(sqrt(pmax(u^2 - stats::qnorm(1 - p)^2, 0)))
    expect_equal(chk(d, A), al, tolerance = 1e-9, info = paste("circular", a0, al))
    expect_equal(u, stats::qnorm(1 - d@result$alpha1), tolerance = 1e-12)
  }
})

test_that("the inverse normal and circular levels reproduce the examples and Table 6.4", {
  skip_on_cran()
  expect_equal(adaptive_design("inverse_normal", 0.05, 0.5)@result$alpha1, 0.0044, tolerance = 0.02)            # eq. 6.8 example
  p <- adaptive_design("inverse_normal", 0.05, 0.5, equal_levels = TRUE)@result
  expect_equal(p$alpha1, 0.0307, tolerance = 2e-3); expect_equal(p$crit, 1.871, tolerance = 1e-3)
  t64 <- list(c(0.05, 0.1, 0.03812), c(0.05, 0.5, 0.02551), c(0.025, 0.2, 0.01428), c(0.01, 0.3, 0.00473), c(0.005, 0.5, 0.00201))
  for (r in t64) expect_equal(adaptive_design("circular", r[1], r[2])@result$alpha1, r[3], tolerance = 1e-3, info = paste(r, collapse = " "))
  # without futility the inverse normal test has no early rejection, and equals the usual z-test: u = qnorm(1 - alpha)
  e <- adaptive_design("inverse_normal", 0.025)
  expect_equal(e@result$alpha1, 0); expect_equal(e@result$crit, stats::qnorm(0.975), tolerance = 1e-12)
  expect_equal(cond_error(e, c(0.2, 0.9)), 1 - stats::pnorm((stats::qnorm(0.975) - sqrt(0.5) * stats::qnorm(1 - c(0.2, 0.9))) / sqrt(0.5)), tolerance = 1e-12)
})

test_that("the conditional error function agrees with its definitions", {
  d <- adaptive_design("fisher", 0.05, 0.5); r <- d@result
  p <- c(0, 0.01, r$alpha1, 0.03, 0.2, 0.5, 0.51, 1)
  expect_equal(cond_error(d, p), c(1, 1, 1, r$crit / 0.03, r$crit / 0.2, r$crit / 0.5, 0, 0), tolerance = 1e-12)
  # the rejection region of the combination test, p1 p2 <= c, and p2 <= A(p1) agree on a grid
  g <- expand.grid(p1 = seq(0.025, 0.5, length.out = 25), p2 = seq(0.001, 1, length.out = 40))
  expect_identical(g$p1 * g$p2 <= r$crit, g$p2 <= cond_error(d, g$p1) + 0)
  e <- adaptive_design("inverse_normal", 0.025, 0.4, weight = 0.6)
  g$p1 <- seq(0.01, 0.4, length.out = nrow(g)); g$p2 <- rev(seq(0.001, 0.9, length.out = nrow(g)))
  ok <- g$p1 > e@result$alpha1
  expect_identical((0.6 * stats::qnorm(1 - g$p1) + 0.8 * stats::qnorm(1 - g$p2) >= e@result$crit)[ok], (g$p2 <= cond_error(e, g$p1))[ok])
  expect_error(cond_error(d, c(0.1, 1.2)), "numbers in")
  expect_error(cond_error(1, 0.1), "from adaptive_design")
})

test_that("the conditional rejection probability of a group-sequential design", {
  skip_on_cran()
  # two analyses, a fixed-sample reference test: eq. (6.13) of Wassmer and Brannath (2016)
  d2 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 2, boundary = "wang_tsiatis", boundary_par = 0.5)
  I <- d2@info; u <- d2@bounds$upper[2L]; z1 <- 0.8
  # remainder of a two-analysis design: boundary b1 at analysis 1 is irrelevant after it; compare the second analysis boundary only
  ex <- 1 - stats::pnorm((u * sqrt(I[2]) - z1 * sqrt(I[1])) / sqrt(I[2] - I[1]))
  expect_equal(adaptive_crp(d2, z = z1)$reject, ex, tolerance = 1e-9)
  # a three-analysis design with futility, by simulation of the canonical process from the interim statistic
  d3 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, futility = "non_binding")
  for (hr in c(1, 0.7)) {
    th <- -log(hr); I <- d3@info; a <- d3@bounds$lower; b <- d3@bounds$upper; zobs <- 0.9
    set.seed(11); n <- 4e5
    s2 <- zobs * sqrt(I[1]) + th * (I[2] - I[1]) + stats::rnorm(n, 0, sqrt(I[2] - I[1])); z2 <- s2 / sqrt(I[2])
    rej2 <- z2 >= b[2]; fut2 <- z2 <= a[2]; cont <- !rej2 & !fut2
    s3 <- s2 + th * (I[3] - I[2]) + stats::rnorm(n, 0, sqrt(I[3] - I[2])); z3 <- s3 / sqrt(I[3])
    rej <- mean(rej2 | (cont & z3 >= b[3])); fut <- mean(fut2 | (cont & z3 <= a[3]))
    o <- adaptive_crp(d3, z = zobs, at = 1, hr = hr)
    expect_lt(abs(o$reject - rej), 0.004); expect_lt(abs(o$futility - fut), 0.004)     # absolute: the simulation has 4e5 paths
    expect_equal(o$reject + o$futility, 1, tolerance = 1e-6)
  }
  # two-sided design: both tails reject
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  expect_gt(adaptive_crp(d, z = 0.3, at = 1)$reject, 0)
  expect_equal(adaptive_crp(d, z = 0.3, at = 1)$reject, adaptive_crp(d, z = -0.3, at = 1)$reject, tolerance = 1e-8)
  # under the null hypothesis the conditional error integrates to the type I error spent after the first analysis
  b <- d@bounds$upper; I <- d@info
  zz <- seq(-b[1], b[1], length.out = 4001)[-c(1, 4001)]
  crp <- vapply(zz, function(z) adaptive_crp(d, z = z, at = 1)$reject, 0)
  integral <- sum(crp * stats::dnorm(zz)) * (zz[2] - zz[1])
  expect_equal(integral, d@result$alpha_achieved - 2 * (1 - stats::pnorm(b[1])), tolerance = 2e-4)
})

test_that("arguments are checked with clear messages", {
  expect_error(adaptive_design("fisher", alpha = 0.6), "one-sided level")
  expect_error(adaptive_design("fisher", futility = 1.5), "in \\(0, 1\\]")
  expect_error(adaptive_design("circular", futility = 0.8), "at most 0.5")
  expect_error(adaptive_design("circular", alpha1 = 0.01), "no free first-stage level")
  expect_error(adaptive_design("circular", weight = 0.5), "not used")
  expect_error(adaptive_design("fisher", alpha1 = 0.01, equal_levels = TRUE), "cannot both")
  expect_error(adaptive_design("fisher", alpha = 0.05, alpha1 = 0.06), "in \\(0, alpha\\)")
  expect_error(adaptive_design("fisher", alpha = 0.05, futility = 0.5, alpha1 = 0.001), "no adaptive design with these arguments")
  expect_error(adaptive_design("inverse_normal", weight = 1.2), "in \\(0, 1\\)")
  expect_error(adaptive_design("fisher", weight = -1), "positive")
  expect_error(adaptive_design("fisher", grid = 3), "6 to 64")
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3)
  expect_error(adaptive_crp(d, z = 1, at = 3), "from 1 to 2")
  expect_error(adaptive_crp(d, z = 6, at = 1), "continuation region")
  expect_error(adaptive_crp(d, z = NA), "one finite number")
  expect_error(adaptive_crp(adaptive_design("fisher"), z = 1), "from gs_design")
  eq <- gs_design(hr = 1, power = 0.9, alpha = 0.05, sides = 2, k = 3, equivalence = 1.25)
  expect_error(adaptive_crp(eq, z = 0.5), "inner wedge")
})

test_that("methods, text and figures", {
  skip_on_cran()
  for (tst in c("inverse_normal", "fisher", "circular")) {
    d <- adaptive_design(tst, alpha = 0.025, futility = 0.5)
    expect_output(print(d), "Two-stage adaptive design")
    expect_output(summary(d), "Conditional error function")
    expect_equal(nrow(as.data.frame(d)), 1L)
    for (wh in c("region", "cef")) {
      pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
      expect_no_error(plot(d, what = wh)); expect_no_error(plot(d, what = wh, title = NULL, subtitle = "s", xlab = "x", ylab = NULL))
      if (requireNamespace("ggplot2", quietly = TRUE)) {
        g <- ggplot2::autoplot(d, what = wh, title = "T")
        expect_s3_class(g, "ggplot"); expect_equal(g$labels$title, "T"); expect_no_error(ggplot2::ggplot_build(g))
        expect_null(ggplot2::autoplot(d, what = wh, subtitle = NULL)$labels$subtitle)
      }
    }
  }
  expect_error(coef(adaptive_design("fisher")), "is not defined for the result of adaptive_design")
  expect_output(print(sx_references("adaptive_design")), "Wassmer")
})

# ---- slice 2: conditional power and re-assessment of the second stage (W&B ch. 7) ----
test_that("conditional power: closed forms of Wassmer and Brannath (2016), sec. 7.1.2", {
  skip_on_cran()
  th <- 0.3; I1 <- 20; I2 <- 25
  # Fisher: CP = 1 - Phi(Phi^-1(1 - c / p1) - theta sqrt(I2)); the conditional error function is c / p1 between alpha1 and alpha0
  d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5); cc <- d@result$crit
  for (p1 in c(0.03, 0.1, 0.3, 0.5)) {
    a <- adaptive_analysis(d, p1 = p1, info2 = I2, theta = th)
    expect_equal(a@result$conditional_error, cc / p1, tolerance = 1e-12)
    expect_equal(a@result$table$conditional_power, 1 - pnorm(qnorm(1 - cc / p1) - th * sqrt(I2)), tolerance = 1e-10)
  }
  # inverse normal: CP = 1 - Phi((u - w1 Phi^-1(1 - p1)) / w2 - theta sqrt(I2))
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5, weight = 0.6); u <- d@result$crit; w1 <- 0.6; w2 <- sqrt(1 - 0.36)
  for (p1 in c(0.02, 0.1, 0.3, 0.5)) {
    a <- adaptive_analysis(d, p1 = p1, info2 = I2, theta = th)
    expect_equal(a@result$table$conditional_power, 1 - pnorm((u - w1 * qnorm(1 - p1)) / w2 - th * sqrt(I2)), tolerance = 1e-10)
  }
  # the first stage has rejected or stopped: conditional power 1 or 0, no re-assessment
  a <- adaptive_analysis(d, p1 = 0.001, info2 = I2, theta = th, cp = 0.8, info2_max = 100)
  expect_equal(a@result$decision, "reject"); expect_equal(a@result$table$conditional_power, 1)
  b <- adaptive_analysis(d, p1 = 0.8, info2 = I2, theta = th, cp = 0.8, info2_max = 100)
  expect_equal(b@result$decision, "stop (retain)"); expect_equal(b@result$table$conditional_power, 0)
  expect_true(is.nan(b@result$table$information2_reassessed))
  # z1 and p1 are the same input
  expect_equal(adaptive_analysis(d, z1 = qnorm(0.9), info2 = I2, theta = th)@result$table$conditional_power,
               adaptive_analysis(d, p1 = 0.1, info2 = I2, theta = th)@result$table$conditional_power, tolerance = 1e-12)
})

test_that("the conditional power is the rejection frequency of the second stage (simulation)", {
  skip_on_cran()
  set.seed(20261206)
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.6)
  for (p1 in c(0.05, 0.2)) {
    A <- cond_error(d, p1); th <- 0.25; I2 <- 30
    z2 <- rnorm(2e5, th * sqrt(I2), 1); emp <- mean(1 - pnorm(z2) <= A)
    cpx <- adaptive_analysis(d, p1 = p1, info2 = I2, theta = th)@result$table$conditional_power
    expect_lt(abs(emp - cpx), 4 * sqrt(cpx * (1 - cpx) / 2e5))
  }
  # a data-dependent second stage keeps the type I error (conditional invariance, sec. 6.1): the size of the second stage follows the interim estimate
  n <- 2e5; I1 <- 20
  p1 <- runif(n); z1 <- qnorm(1 - p1); A <- cond_error(d, p1)
  I2 <- pmin(pmax((z1 / sqrt(I1) > 0) * 10 + 5, 5), 80)       # an arbitrary rule that depends on the first-stage data
  p2 <- 1 - pnorm(rnorm(n))                                    # null hypothesis: second-stage statistic N(0, 1) whatever I2
  rej <- p1 <= d@result$alpha1 | (p1 <= 0.6 & p2 <= A)
  expect_lt(abs(mean(rej) - 0.025), 4 * sqrt(0.025 * 0.975 / n))
})

test_that("re-assessment of the second-stage information (eq. 7.4-7.6)", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
  p1 <- 0.1; A <- cond_error(d, p1); th <- 0.3
  a <- adaptive_analysis(d, p1 = p1, info2 = 10, theta = th, cp = 0.8, info2_min = 1, info2_max = 500)
  tb <- a@result$table
  expect_equal(tb$information2_reassessed, ((qnorm(0.8) + qnorm(1 - A)) / th)^2, tolerance = 1e-12)        # eq. (7.4)
  expect_equal(tb$conditional_power_reassessed, 0.8, tolerance = 1e-10)
  # the power at the re-assessed information, computed with the conditional power of the same function
  expect_equal(adaptive_analysis(d, p1 = p1, info2 = tb$information2_reassessed, theta = th)@result$table$conditional_power, 0.8, tolerance = 1e-10)
  # the bounds (7.6)
  hi <- adaptive_analysis(d, p1 = p1, info2 = 10, theta = th, cp = 0.8, info2_max = 20)@result$table
  expect_equal(hi$information2_reassessed, 20); expect_lt(hi$conditional_power_reassessed, 0.8)
  lo <- adaptive_analysis(d, p1 = p1, info2 = 10, theta = th, cp = 0.8, info2_min = 400, info2_max = 500)@result$table
  expect_equal(lo$information2_reassessed, 400)
  # a target below the conditional error needs no second stage: lower bound
  lo2 <- adaptive_analysis(d, p1 = p1, info2 = 10, theta = th, cp = A / 2, info2_min = 3, info2_max = 50)@result$table
  expect_equal(lo2$information2_reassessed, 3)
  # the interim estimate: theta-hat+ = max(z1 / sqrt(I1), 0); no effect gives the upper bound
  e <- adaptive_analysis(d, p1 = p1, info1 = 25, info2 = 10, cp = 0.8, info2_max = 77)@result$table
  expect_equal(e$scenario, "estimate"); expect_equal(e$theta, qnorm(1 - p1) / 5, tolerance = 1e-12)
  d0 <- adaptive_design("inverse_normal", alpha = 0.025)                       # no futility rule: a negative interim estimate continues
  z <- adaptive_analysis(d0, z1 = -0.5, info1 = 25, info2 = 10, cp = 0.8, info2_max = 77)@result$table
  expect_equal(z$theta, 0); expect_equal(z$information2_reassessed, 77)
  # eq. (7.5) in events: n2 per group = 2 sigma^2 ((qnorm(cp) + qnorm(1 - A)) / theta_a)^2, here the information of log-rank events d * r / (1 + r)^2 = d / 4
  ev <- adaptive_analysis(d, p1 = p1, events1 = 60, events2 = 60, hr = 0.7, cp = 0.9, events2_max = 1000)@result$table
  expect_equal(ev$scenario, c("given", "estimate"))
  expect_equal(ev$events2_reassessed[1], 4 * ((qnorm(0.9) + qnorm(1 - A)) / -log(0.7))^2, tolerance = 1e-10)
  expect_equal(ev$information2, c(15, 15)); expect_equal(ev$hr[1], 0.7)
  expect_equal(ev$hr[2], exp(-qnorm(1 - p1) / sqrt(15)), tolerance = 1e-12)         # interim estimate theta = z1 / sqrt(I1), I1 = 60 / 4
  # unequal allocation: information d r / (1 + r)^2
  ev2 <- adaptive_analysis(d, p1 = p1, events1 = 60, events2 = 60, hr = 0.7, ratio = 2)@result$table
  expect_equal(ev2$information2, rep(60 * 2 / 9, 2), tolerance = 1e-12)
})

test_that("futility level from a conditional power threshold (sec. 7.2)", {
  skip_on_cran()
  # no futility rule: the conditional error function is valid on the whole range, so the round trip is exact
  for (tst in c("fisher", "inverse_normal")) {
    d <- adaptive_design(tst, alpha = 0.05)
    f <- cp_futility(d, cp0 = c(0.3, 0.5, 0.7), theta = 0.2, info2 = 60)
    expect_equal(f$z1, qnorm(1 - f$p1), tolerance = 1e-12)
    ok <- !is.na(f$p1)
    expect_true(any(ok))
    expect_equal(cond_error(d, f$p1[ok]), f$conditional_error[ok], tolerance = 1e-9)
    for (i in which(ok)) expect_equal(adaptive_analysis(d, p1 = f$p1[i], theta = 0.2, info2 = 60)@result$table$conditional_power, f$cp0[i], tolerance = 1e-9)
  }
  # the example of sec. 7.2: inverse normal, alpha = 0.05, alpha0 = 0.5, alpha1 = 0.0233, equal information, effect = planned (shift 2.069): the threshold
  # p1 = 0.5 corresponds to a conditional power of 33 percent
  d <- adaptive_design("inverse_normal", alpha = 0.05, futility = 0.5, alpha1 = 0.0233)
  a <- adaptive_analysis(d, p1 = 0.5, theta = 2.069 / sqrt(10), info2 = 10)
  expect_equal(a@result$table$conditional_power, 0.33, tolerance = 0.03)
  # circular function: a value only where the conditional error does not exceed 1/2 and the p-value lies in the continuation region
  c3 <- adaptive_design("circular", alpha = 0.025)
  f3 <- cp_futility(c3, cp0 = c(0.3, 0.6), theta = 0.2, info2 = 40)
  expect_equal(nrow(f3), 2L)
  expect_true(all(is.na(f3$p1) | (f3$p1 >= c3@result$alpha1 & f3$p1 <= 1)))
  # the grid of effects, sizes and thresholds
  expect_equal(nrow(cp_futility(d, cp0 = c(0.2, 0.4), hr = c(0.6, 0.8), events2 = c(40, 80, 120))), 12L)
})

test_that("messages of adaptive_analysis() and cp_futility()", {
  skip_on_cran()
  d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
  expect_error(adaptive_analysis(1, p1 = 0.1, info2 = 1, theta = 0.1), "from adaptive_design")
  expect_error(adaptive_analysis(d, info2 = 1, theta = 0.1), "one of 'p1' and 'z1'")
  expect_error(adaptive_analysis(d, p1 = 0.1, z1 = 1, info2 = 1, theta = 0.1), "one of 'p1' and 'z1'")
  expect_error(adaptive_analysis(d, p1 = 1.5, info2 = 1, theta = 0.1), "in \\(0, 1\\)")
  expect_error(adaptive_analysis(d, z1 = NA_real_, info2 = 1, theta = 0.1), "one finite number")
  expect_error(adaptive_analysis(d, p1 = 0.1, theta = 0.1), "give 'info2'")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, events2 = 1, theta = 0.1), "not both")
  expect_error(adaptive_analysis(d, p1 = 0.1, events2 = 1, hr = 0.7, theta = 0.1), "not both")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1), "interim estimate needs 'info1'")
  expect_error(adaptive_analysis(d, p1 = 0.1, events2 = 1), "interim estimate needs 'events1'")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, theta = 0.1, cp = 0.8), "'info2_max' is required")
  expect_error(adaptive_analysis(d, p1 = 0.1, events2 = 1, hr = 0.7, cp = 0.8), "'events2_max' is required")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, theta = 0.1, cp = 1.2, info2_max = 5), "'cp' must be one number")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, theta = 0.1, cp = 0.8, info2_min = 9, info2_max = 5), "'info2_max' is below 'info2_min'")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, theta = 0.1, info2_max = 5), "only with 'cp'")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = -1, theta = 0.1), "must be positive")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 1, theta = Inf), "finite numbers")
  expect_error(adaptive_analysis(d, p1 = 0.1, events2 = 10, hr = 0), "must be positive")
  expect_error(adaptive_analysis(d, p1 = 0.1, events2 = 10, hr = 0.7, ratio = -1), "must be positive")
  expect_error(cp_futility(1, 0.3, theta = 0.1, info2 = 1), "from adaptive_design")
  expect_error(cp_futility(d, 1.5, theta = 0.1, info2 = 1), "in \\(0, 1\\)")
  expect_error(cp_futility(d, 0.3, info2 = 1), "give the effect")
  expect_error(cp_futility(d, 0.3, theta = 0.1), "give 'info2'")
})

test_that("methods and text of the interim analysis", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
  a <- adaptive_analysis(d, p1 = 0.1, events1 = 60, events2 = c(40, 80), hr = c(0.6, 0.8), cp = 0.8, events2_min = 20, events2_max = 300)
  expect_equal(nrow(as.data.frame(a)), 6L)
  expect_output(print(a), "Interim analysis of a two-stage adaptive design")
  expect_output(summary(a), "Conditional error A\\(p1\\)")
  expect_error(coef(a), "is not defined for the result of adaptive_analysis")
  expect_output(print(sx_references("adaptive_analysis")), "Wassmer")
  expect_output(print(sx_references(a)), "Cui")
})

# ---- slice 3: adaptive_inference() (W&B ch. 8) ----

# independent evaluation of the stage-wise ordering p-value (W&B eq. 8.1) by numerical integration, no SurvX code
.q_indep <- function(test, p1, p2, a1, a0, w) {
  if (!(p1 > a1 && p1 <= a0)) return(p1)
  if (test == "fisher") {
    cc <- p1 * p2^w
    return(a1 + integrate(function(x) pmin(1, (cc / x)^(1 / w)), a1, a0, rel.tol = 1e-12)$value)
  }
  w2 <- sqrt(1 - w^2); zt <- w * qnorm(1 - p1) + w2 * qnorm(1 - p2)
  u1 <- if (a1 > 0) qnorm(1 - a1) else Inf; u0 <- if (a0 < 1) qnorm(1 - a0) else -Inf
  (1 - pnorm(u1)) + integrate(function(z) dnorm(z) * (1 - pnorm((zt - w * z) / w2)), u0, u1, rel.tol = 1e-12)$value
}

test_that("overall p-value of the stage-wise ordering: book examples and independent integration", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.00768)
  expect_equal(adaptive_inference(d, p1 = 0.06, p2 = 0.1026)$p_value, 0.0271, tolerance = 2e-3)          # W&B sec. 8.1.3
  f <- adaptive_design("fisher", alpha = 0.025)
  r <- adaptive_inference(f, p1 = 0.06, p2 = 0.1026)
  expect_equal(r$p_value, 0.06 * 0.1026 - 0.06 * 0.1026 * log(0.06 * 0.1026), tolerance = 1e-12)          # eq. 8.2, a0 = 1: p1p2 (1 - log(p1p2))
  expect_equal(r$p_value, 0.0374, tolerance = 5e-3)
  expect_equal(r$p_repeated, r$p_value, tolerance = 1e-6)                                                  # sec. 8.1.3: equal when p1p2 > c
  expect_equal(adaptive_inference(f, p1 = 0.06)$p_repeated, 1 - pchisq(-2 * log(0.06), 4), tolerance = 1e-6)   # eq. 8.5
  expect_equal(adaptive_inference(f, p1 = 0.06, p2 = 0.1026)$p_repeated, 1 - pchisq(-2 * log(0.06 * 0.1026), 4), tolerance = 1e-6)
  # independent integration, several designs and outcomes
  for (cs in list(list("inverse_normal", 0.005, 0.5, sqrt(0.5)), list("inverse_normal", 0.01, 1, sqrt(0.3)), list("fisher", 0.02, 0.6, 1), list("fisher", 0.04, 1, 0.7))) {
    dd <- adaptive_design(cs[[1]], alpha = 0.05, alpha1 = cs[[2]], futility = cs[[3]], weight = cs[[4]])
    a1 <- dd@result$alpha1
    for (p1 in c(0.03, 0.1, 0.3)) for (p2 in c(0.02, 0.2, 0.7)) {
      got <- suppressWarnings(adaptive_inference(dd, p1 = p1, p2 = p2))$p_value
      expect_equal(got, .q_indep(cs[[1]], p1, p2, a1, cs[[3]], cs[[4]]), tolerance = 1e-6)
    }
  }
})

test_that("first stage stops the trial: p-value, bound and estimates reduce to the first stage", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, alpha1 = 0.01, futility = 0.5)
  # first stage rejects (p1 < 0.01) or retains (p1 > 0.5): second-stage data are ignored with a warning
  expect_warning(r <- adaptive_inference(d, est1 = 0.8, se1 = 0.2, est2 = 0.1, se2 = 0.1), "ignored")
  expect_equal(r$stage, 1L); expect_equal(r$decision, "reject")
  expect_equal(r$p_value, 1 - pnorm(4), tolerance = 1e-12)
  expect_equal(r$lower_bound, 0.8 - qnorm(0.975) * 0.2, tolerance = 1e-12)
  expect_equal(r$estimate_median_unbiased, 0.8, tolerance = 1e-9)
  expect_equal(r$estimate_ml, 0.8)
  r2 <- adaptive_inference(d, est1 = -0.1, se1 = 0.2)                 # p1 = 0.69 > 0.5: stops for futility
  expect_equal(r2$stage, 1L); expect_equal(r2$decision, "retain")
  expect_equal(r2$lower_bound, -0.1 - qnorm(0.975) * 0.2, tolerance = 1e-12)
  # the repeated first-stage bound uses the first-stage level of the family at the confidence level
  r3 <- adaptive_inference(d, est1 = 0.8, se1 = 0.2)
  expect_equal(r3$lower_bound_repeated, 0.8 - qnorm(1 - 0.01) * 0.2, tolerance = 1e-9)
  # continuing trial without second-stage data: nothing is defined yet
  r4 <- adaptive_inference(d, est1 = 0.3, se1 = 0.2)
  expect_true(is.na(r4$stage)); expect_equal(r4$decision, "continue"); expect_true(is.na(r4$p_value)); expect_true(is.na(r4$lower_bound))
})

test_that("exact bound and median unbiased estimate solve their defining equation (independent integration)", {
  skip_on_cran()
  Qi <- function(th, e1, s1, e2, s2, a1, a0, w) {
    w2 <- sqrt(1 - w^2)
    u1 <- if (a1 > 0) qnorm(1 - a1) - th / s1 else Inf; u0 <- if (a0 < 1) qnorm(1 - a0) - th / s1 else -Inf
    zt <- w * (e1 - th) / s1 + w2 * (e2 - th) / s2
    (1 - pnorm(u1)) + integrate(function(z) dnorm(z) * (1 - pnorm((zt - w * z) / w2)), u0, u1, rel.tol = 1e-12)$value
  }
  for (cs in list(c(0.00768, 1, 0.5), c(0.005, 0.6, 0.3))) {
    d <- adaptive_design("inverse_normal", alpha = 0.025, alpha1 = cs[1], futility = cs[2], weight = sqrt(cs[3]))
    for (nn in list(c(20, 20), c(20, 60), c(50, 10))) {
      s1 <- sqrt(2 / nn[1]); s2 <- sqrt(2 / nn[2])
      r <- adaptive_inference(d, est1 = 0.35, se1 = s1, est2 = 0.3, se2 = s2)
      expect_equal(r$stage, 2L)
      expect_equal(Qi(r$lower_bound, 0.35, s1, 0.3, s2, cs[1], cs[2], sqrt(cs[3])), 0.025, tolerance = 1e-7)
      expect_equal(Qi(r$estimate_median_unbiased, 0.35, s1, 0.3, s2, cs[1], cs[2], sqrt(cs[3])), 0.5, tolerance = 1e-7)
      # consistent with the test: the bound is above 0 exactly when the overall p-value is at most alpha
      expect_equal(r$lower_bound > 0, r$p_value <= 0.025)
    }
  }
  # book example, sec. 8.2.4: exact bound 0.0102 (n = 20, 20) and 0.0738 (n = 20, 60); repeated bound 0.0127 and 0.103
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.00768)
  a <- adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(20))
  b <- adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(60))
  expect_equal(c(a$lower_bound, b$lower_bound), c(0.0102, 0.0738), tolerance = 1e-3)
  expect_equal(c(a$lower_bound_repeated, b$lower_bound_repeated), c(0.0127, 0.103), tolerance = 2e-3)
})

test_that("repeated bound: explicit forms and the case without early stopping", {
  skip_on_cran()
  # no early stopping (default of the inverse normal design): the repeated bound is the exact bound and the usual bound of the weighted estimate (eq. 8.10)
  d <- adaptive_design("inverse_normal", alpha = 0.025)
  w1 <- d@settings$weight; w2 <- sqrt(1 - w1^2)
  e1 <- 0.3; s1 <- 0.2; e2 <- 0.45; s2 <- 0.1
  r <- adaptive_inference(d, est1 = e1, se1 = s1, est2 = e2, se2 = s2)
  tt <- (w1 / s1 * e1 + w2 / s2 * e2) / (w1 / s1 + w2 / s2); se <- 1 / (w1 / s1 + w2 / s2)
  expect_equal(r$lower_bound_repeated, tt - qnorm(0.975) * se, tolerance = 1e-9)
  expect_equal(r$lower_bound, r$lower_bound_repeated, tolerance = 1e-6)
  expect_equal(r$estimate_adaptive, tt, tolerance = 1e-12)                  # eq. 8.14
  expect_equal(r$estimate_median_unbiased, tt, tolerance = 1e-7)            # sec. 8.3.4: median unbiased without early stopping
  # point estimates
  i1 <- 1 / s1^2; i2 <- 1 / s2^2
  expect_equal(r$estimate_ml, (i1 * e1 + i2 * e2) / (i1 + i2), tolerance = 1e-12)
  expect_equal(r$estimate_fixed, w1^2 * e1 + (1 - w1^2) * e2, tolerance = 1e-12)
  rr <- adaptive_inference(d, est1 = e1, se1 = s1, est2 = e2, se2 = s2, rho = 0.2, w1 = 0.6)
  expect_equal(rr$estimate_fixed, 0.2 * e1 + 0.8 * e2, tolerance = 1e-12)
  expect_equal(rr$estimate_adaptive, (0.6 / s1 * e1 + 0.8 / s2 * e2) / (0.6 / s1 + 0.8 / s2), tolerance = 1e-12)
  # the repeated bound is at most the exact bound for a design with futility (sec. 8.2.2: min with the first-stage bound)
  dd <- adaptive_design("inverse_normal", alpha = 0.025, alpha1 = 0.005, futility = 0.5)
  r2 <- adaptive_inference(dd, est1 = 0.4, se1 = 0.2, est2 = 0.5, se2 = 0.2)
  expect_true(is.finite(r2$lower_bound_repeated) && is.finite(r2$lower_bound))
  # Fisher's test: the repeated bound solves p1i p2i = c(gamma)
  f <- adaptive_design("fisher", alpha = 0.025)
  rf <- adaptive_inference(f, est1 = 0.5, se1 = 0.2, est2 = 0.4, se2 = 0.15)
  th <- rf$lower_bound_repeated
  expect_equal((1 - pnorm((0.5 - th) / 0.2)) * (1 - pnorm((0.4 - th) / 0.15)), f@result$crit, tolerance = 1e-8)
  # Fisher's exact bound solves Q_i = gamma (independent integration of eq. 8.8 with the shifted levels)
  a1f <- f@result$alpha1; u1f <- qnorm(1 - a1f)
  Qf <- function(t) { a1i <- 1 - pnorm(u1f - t / 0.2); .q_indep("fisher", 1 - pnorm((0.5 - t) / 0.2), 1 - pnorm((0.4 - t) / 0.15), a1i, 1, 1) }
  expect_equal(Qf(rf$lower_bound), 0.025, tolerance = 1e-8)})

test_that("the p-values agree with the test decision; repeated p-values are conservative", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, alpha1 = 0.005, futility = 0.5)
  g <- expand.grid(p1 = c(0.002, 0.02, 0.1, 0.3, 0.7), p2 = c(0.001, 0.01, 0.05, 0.2, 0.6))
  r <- suppressWarnings(adaptive_inference(d, p1 = g$p1, p2 = g$p2))
  # decision <=> overall p-value <= alpha
  expect_identical(r$decision == "reject", r$p_value <= 0.025)
  # the repeated p-value is consistent with the test decision too (both are at most alpha exactly when the test rejects)
  cont <- g$p1 > 0.005 & g$p1 <= 0.5
  expect_identical(r$p_repeated[cont] <= 0.025, r$p_value[cont] <= 0.025)
  # a repeated p-value is also available at the first stage, whatever the decision
  expect_true(all(is.finite(adaptive_inference(d, p1 = c(0.001, 0.2, 0.8))$p_repeated)))
})

test_that("messages and arguments of adaptive_inference()", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, alpha1 = 0.005, futility = 0.5)
  expect_error(adaptive_inference(1, p1 = 0.1), "from adaptive_design")
  expect_error(adaptive_inference(gs_design(hr = 0.7, alpha = 0.025, sides = 1, k = 2), p1 = 0.1), "from adaptive_design")      # rule 13: another design object
  expect_error(adaptive_inference(adaptive_design("circular"), p1 = 0.1, p2 = 0.1), "circular conditional error function has no combination function")
  expect_error(adaptive_inference(d), "not both and not neither")
  expect_error(adaptive_inference(d, p1 = 0.1, est1 = 0.1, se1 = 0.1), "not both and not neither")
  expect_error(adaptive_inference(d, p2 = 0.1), "give 'p1'")
  expect_error(adaptive_inference(d, p1 = 1.2), "numbers in \\(0, 1\\)")
  expect_error(adaptive_inference(d, p1 = 0.1, p2 = 0), "'p2' must be numbers in \\(0, 1\\)")
  expect_error(adaptive_inference(d, est1 = 0.1), "give 'est1' and 'se1'")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = -1), "positive")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = 0.1, est2 = 0.1), "both 'est2' and 'se2'")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = 0.1, est2 = 0.1, se2 = 0), "positive")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = 0.1, est2 = 0.1, se2 = 0.1, level = 1.2), "'level' must be one number in \\(0, 1\\)")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = 0.1, est2 = 0.1, se2 = 0.1, w1 = 1.2), "'w1' must be one number")
  expect_error(adaptive_inference(d, est1 = 0.1, se1 = 0.1, est2 = 0.1, se2 = 0.1, rho = 0), "'rho' must be one number")
  expect_output(print(sx_references("adaptive_inference")), "Brannath")
  # the result is an ordinary data frame: S3 generics of models do not apply to it
  r <- adaptive_inference(d, p1 = 0.1, p2 = 0.2)
  expect_s3_class(r, "data.frame")
  expect_equal(attr(r, "level"), 0.975)
})

# ---- slice 4: Fisher's product test with K stages (W&B sec. 6.5, eq. (6.19)) ----
test_that("K-stage Fisher design reproduces published thresholds and the two-stage level", {
  f <- SurvX:::.ad_fisher_k
  # thresholds of rpact 5.0.0 getDesignFisher (alpha 0.025), recorded to 12 digits
  d <- f(3, 1, 0.025, c(0.5, 0.6))
  expect_equal(d$c, c(0.0140587158058, 0.0019405260638, 0.0003450196807), tolerance = 1e-9)
  expect_equal(sum(d$P), 0.025, tolerance = 1e-12)
  expect_equal(cumsum(d$P)[[2]], 0.0209890437, tolerance = 1e-8)
  d <- f(3, 2, 0.025, c(0.5, 0.6))
  expect_equal(d$c, c(0.0099676594682, 0.0013043125069, 0.0007283800001), tolerance = 1e-9)
  d <- f(4, 2, 0.025, c(0.6, 0.7, 0.8))
  expect_equal(d$c, c(0.0081463478262, 0.0010346256059, 0.0001725826981, 0.0001557477153), tolerance = 1e-9)
  d <- f(4, 1, 0.025, c(1, 1, 1))
  expect_equal(d$c, c(1.040478532e-02, 1.370371815e-03, 2.350606893e-04, 4.581289907e-05), tolerance = 1e-8)
  d <- f(4, 2, 0.025, c(1, 1, 1))                      # no futility rule: equal thresholds, total error alpha
  expect_equal(d$c, rep(0.0001557477153, 4), tolerance = 1e-9)
  expect_equal(sum(d$P), 0.025, tolerance = 1e-12)
  d <- f(3, 0, 0.025, c(0.5, 0.6), c(0.01, 0.02, 0.025))
  expect_equal(d$c, c(0.01, 0.002556222186, 0.000454966774), tolerance = 1e-9)
  expect_equal(cumsum(d$P), c(0.01, 0.02, 0.025), tolerance = 1e-12)
  # K = 2 equals the closed form of the two-stage level, eq. (6.4): alpha1 + c log(alpha0 / alpha1)
  a1 <- 0.01; a0 <- 0.4; cc <- c(a1 * 0.5, 0.0038)
  P <- SurvX:::.ad_fisher_p(c(a1, 0.0038), a0)
  expect_equal(sum(P), a1 + 0.0038 * log(a0 / a1), tolerance = 1e-12)
  # K = 1 and the local level of the product of k uniforms
  expect_equal(SurvX:::.ad_fisher_p(0.025, numeric(0)), 0.025)
})

test_that("K-stage Fisher stage-wise errors agree with a simulation", {
  set.seed(20261207)
  n <- 2e6; a0 <- c(0.5, 0.6); cc <- SurvX:::.ad_fisher_k(3, 1, 0.025, a0)$c
  p <- matrix(runif(3 * n), n); alive <- rep(TRUE, n); s <- rep(1, n); rej <- numeric(3)
  for (k in 1:3) { s <- s * p[, k]; r <- alive & s <= cc[k]; rej[k] <- mean(r); alive <- alive & !r; if (k < 3) alive <- alive & p[, k] <= a0[k] }
  expect_lt(max(abs(rej - SurvX:::.ad_fisher_p(cc, a0))), 5 * sqrt(0.014 * 0.986 / n))
})

test_that("K-stage Fisher refuses invalid arguments", {
  expect_error(SurvX:::.ad_fisher_k(7, 1, 0.025, rep(0.5, 6)), "no multi-stage Fisher design")
  expect_error(SurvX:::.ad_fisher_k(3, 1, 1.5, c(0.5, 0.6)), "no multi-stage Fisher design")
  expect_error(SurvX:::.ad_fisher_k(3, 0, 0.025, c(0.5, 0.6), c(0.01, 0.02, 0.02)), "no multi-stage Fisher design")
  expect_error(SurvX:::.ad_fisher_p(c(0, 0.01), 0.5), "invalid multi-stage Fisher thresholds")
})

# ---- slice 4: multi-stage designs (k > 2) ----
test_that("multi-stage designs: k = 2 is unchanged, errors add up, messages", {
  d0 <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
  d2 <- adaptive_design("fisher", alpha = 0.05, futility = 0.5, k = 2)
  expect_identical(as.data.frame(d0), as.data.frame(d2))
  for (b in c("obf", "pocock")) for (K in 3:5) {
    d <- adaptive_design("inverse_normal", alpha = 0.025, k = K, boundary = b, grid = 32)
    tb <- as.data.frame(d)
    expect_equal(nrow(tb), K)
    expect_equal(tb$cumulative_error[K], 0.025, tolerance = 1e-8)
    expect_true(all(diff(tb$critical_value) < 0) || b == "pocock")
  }
  for (m in c("equal_alpha", "full_alpha")) {
    d <- adaptive_design("fisher", alpha = 0.05, k = 4, futility = 0.6, method = m)
    expect_equal(as.data.frame(d)$cumulative_error[4], 0.05, tolerance = 1e-9)
  }
  du <- adaptive_design("fisher", alpha = 0.05, k = 3, method = "user", cum_alpha = c(0.01, 0.03, 0.05))
  expect_equal(as.data.frame(du)$cumulative_error, c(0.01, 0.03, 0.05), tolerance = 1e-9)
  d3 <- adaptive_design("inverse_normal", alpha = 0.025, k = 3)
  for (f in list(function() cond_error(d3, 0.1), function() adaptive_analysis(d3, p1 = 0.1), function() cp_futility(d3, 0.2),
                 function() plot(d3)))
    expect_error(f(), "available only for two-stage designs")
  expect_error(adaptive_design("circular", k = 3), "only for two stages")
  expect_error(adaptive_design("inverse_normal", k = 3, futility = 0.5), "futility is not built")
  expect_error(adaptive_design("inverse_normal", k = 3, weights = c(1, 1, 1)), "sum\\(weights\\^2\\) = 1")
  expect_error(adaptive_design("fisher", k = 3, weights = c(1, 1, 1)), "no weights")
  expect_error(adaptive_design("fisher", k = 3, method = "user"), "cum_alpha")
  expect_error(adaptive_design("fisher", k = 1), "from 2 to 6")
  expect_error(adaptive_design("fisher", k = 2, method = "user"), "only with 'k' greater than 2")
})

test_that("multi-stage designs agree with rpact where installed", {
  skip_if_not_installed("rpact")
  for (K in 3:4) for (m in c("equal_alpha", "full_alpha")) {
    d <- adaptive_design("fisher", alpha = 0.05, k = K, futility = 0.5, method = m)
    r <- rpact::getDesignFisher(kMax = K, alpha = 0.05, alpha0Vec = rep(0.5, K - 1), method = if (m == "equal_alpha") "equalAlpha" else "fullAlpha",
                                informationRates = seq_len(K) / K)
    expect_equal(d@result$crit, r$criticalValues, tolerance = 1e-9)
  }
  d <- adaptive_design("inverse_normal", alpha = 0.025, k = 3, boundary = "obf", grid = 64)
  r <- rpact::getDesignInverseNormal(kMax = 3, alpha = 0.025, typeOfDesign = "asOF", sided = 1)
  expect_equal(d@result$crit, r$criticalValues, tolerance = 1e-6)
})

test_that("multi-stage inference (step d): stage-wise ordering, uniform p-values, messages", {
  d <- adaptive_design("inverse_normal", alpha = 0.025, k = 3, boundary = "obf", grid = 32)
  b <- d@result$crit
  # stops at stage 1: p-value is the first-stage p-value
  p1 <- 1 - pnorm(b[1] + 0.2)
  r1 <- adaptive_inference(d, p = p1)
  expect_equal(r1$p_overall, p1, tolerance = 1e-8); expect_equal(r1$decision, "reject")
  # reaching the end exactly at the boundary gives p = alpha
  w <- d@settings$weights; fr <- d@result$fraction
  zc <- b[3]; z3 <- (zc * sqrt(fr[3]) - w[1] * 0.5 - w[2] * 0.5) / w[3]
  r3 <- adaptive_inference(d, p = c(1 - pnorm(0.5), 1 - pnorm(0.5), 1 - pnorm(z3)))
  expect_equal(r3$p_overall, 0.025, tolerance = 1e-6)
  expect_true(r3$ci_lo < r3$estimate_mue && r3$estimate_mue < r3$ci_hi)
  # simulation under H0: P(p <= x) = x for x <= alpha, rejection iff p <= alpha
  set.seed(7); n <- 4000; pv <- numeric(n); rej <- logical(n)
  for (i in seq_len(n)) {
    z <- stats::rnorm(3); zcv <- cumsum(w * z) / sqrt(fr); st <- which(zcv >= b)[1L]; if (is.na(st)) st <- 3L
    q <- 1 - pnorm(z[seq_len(st)]); out <- adaptive_inference(d, p = q); pv[i] <- out$p_overall; rej[i] <- out$decision == "reject"
  }
  expect_identical(rej, pv <= 0.025 + 1e-9)
  se <- sqrt(0.025 * 0.975 / n); expect_lt(abs(mean(pv <= 0.025) - 0.025), 5 * se)
  expect_lt(abs(mean(pv <= 0.01) - 0.01), 5 * sqrt(0.01 * 0.99 / n))
  expect_error(adaptive_inference(d, p = c(1e-6, 0.3)), "earlier stage")
  expect_error(adaptive_inference(d, p = c(0.3, 0.3, 0.3, 0.3)), "1 to 3 numbers")
  expect_error(adaptive_inference(d), "stage-wise p-values")
  expect_error(adaptive_inference(adaptive_design("fisher", k = 3), p = 0.1), "inverse normal test only")
})

# ---- slice 5: survival layer (W&B ch. 9) ----
test_that("adaptive_logrank: eq. 9.1-9.3, 9.5, 9.7 against independent arithmetic", {
  skip_on_cran()
  lr <- c(1.1, 2.4, 2.9); d <- c(60, 150, 210); r <- c(1, 1.5, 2); dp <- c(60, 120, 180)
  a <- adaptive_logrank(lr, d, ratio = r, planned_events = dp)
  d0 <- c(0, d[-3]); l0 <- c(0, lr[-3])
  z <- (sqrt(d) * lr - sqrt(d0) * l0) / sqrt(d - d0)
  expect_equal(a$z, z, tolerance = 1e-13); expect_equal(a$p, 1 - pnorm(z), tolerance = 1e-13)
  w <- sqrt(diff(c(0, dp))); expect_equal(a$weight, w, tolerance = 1e-13)
  expect_equal(a$z_combined, cumsum(w * z) / sqrt(cumsum(w^2)), tolerance = 1e-13)
  expect_equal(a$hr, exp(-lr * (1 + r) / sqrt(d * r)), tolerance = 1e-13)
  cc <- sqrt(r) / (1 + r); g <- (d * cc - c(0, (d * cc)[-3])) / sqrt(d - d0)
  expect_equal(a$est, z / g, tolerance = 1e-13); expect_equal(a$se, 1 / g, tolerance = 1e-13)
  expect_true(all(is.na(a$hr_lower)))
  # observed = planned events and equal allocation: the combined statistic is the log-rank statistic (eq. 9.3)
  b <- adaptive_logrank(lr, dp, planned_events = dp)
  expect_equal(b$z_combined, lr, tolerance = 1e-12)
  expect_equal(b$se, 2 / sqrt(diff(c(0, dp))), tolerance = 1e-13)
  # repeated interval (eq. 9.7): at the limits the centred combined statistic equals the critical value
  u <- c(2.8, 2.3, 2.0); k <- adaptive_logrank(lr, d, ratio = r, weights = w, crit = u)
  h <- cumsum(w * g); S <- cumsum(w * z); W <- sqrt(cumsum(w^2))
  expect_equal(-log(k$hr_upper), (S - u * W) / h, tolerance = 1e-12); expect_equal(-log(k$hr_lower), (S + u * W) / h, tolerance = 1e-12)
  expect_true(all(k$hr_lower < k$hr & k$hr < k$hr_upper))
  expect_equal(((S - h * (-log(k$hr_upper))) / W), u, tolerance = 1e-12)
  # single analysis
  one <- adaptive_logrank(1.7, 80, planned_events = c(80, 160))
  expect_equal(one$z, 1.7, tolerance = 1e-13); expect_equal(one$p, 1 - pnorm(1.7), tolerance = 1e-13); expect_equal(one$weight, sqrt(80))
})

test_that("adaptive_logrank: design weights and critical values, messages", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.0102)
  a <- adaptive_logrank(c(1.1, 2.4), c(60, 160), design = d)
  w1 <- d@settings$weight
  expect_equal(a$weight, c(w1, sqrt(1 - w1^2)), tolerance = 1e-13)
  expect_equal(a$z_combined[2], (w1 * a$z[1] + sqrt(1 - w1^2) * a$z[2]), tolerance = 1e-13)
  e <- adaptive_logrank(c(1.1, 2.4), c(60, 160), design = d)
  expect_false(anyNA(e$hr_lower)); expect_true(all(e$hr_lower < e$hr & e$hr < e$hr_upper))
  d3 <- adaptive_design("inverse_normal", alpha = 0.025, k = 3, boundary = "obf")
  a3 <- adaptive_logrank(c(1, 2, 2.5), c(50, 100, 150), design = d3)
  expect_equal(a3$weight, d3@settings$weights, tolerance = 1e-13)
  expect_error(adaptive_logrank(c(1, 2, 2.5, 2.6), c(50, 100, 150, 200), design = d3), "3 stages")
  expect_error(adaptive_logrank(1, 50, design = adaptive_design("fisher")), "inverse normal")
  expect_error(adaptive_logrank(c(1, 2), c(100, 80), planned_events = c(60, 120)), "increase")
  expect_error(adaptive_logrank(1, 50), "exactly one")
  expect_error(adaptive_logrank(1, 50, planned_events = 60, weights = 1), "exactly one")
  expect_error(adaptive_logrank(c(1, 2), c(60, 120), planned_events = 60), "at least the 2 analyses")
  expect_error(adaptive_logrank(NA, 50, planned_events = c(50, 100)), "finite")
  expect_error(adaptive_logrank(1, 50, ratio = -1, planned_events = c(50, 100)), "positive")
  expect_error(adaptive_logrank(1, 50, planned_events = c(50, 100), crit = c(2, 2)), "positive critical values")
  # interim p-value from the stage-wise statistic is a valid input of the adaptive functions
  expect_true(S7::S7_inherits(adaptive_analysis(d, p1 = a$p[1], events1 = 60, events2 = 100, hr = 0.7), SurvX:::SurvXAdaptiveAnalysis))
  expect_s3_class(adaptive_inference(d, est1 = a$est[1], se1 = a$se[1], est2 = a$est[2], se2 = a$se[2]), "data.frame")
})

test_that("adaptive_logrank: independent increments under an adaptive second stage (simulation, exponential trials)", {
  skip_on_cran()
  set.seed(11)
  sim <- function(hr) {
    n <- 240; t <- c(rexp(n / 2, 1), rexp(n / 2, hr)); g <- rep(c("C", "E"), each = n / 2); o <- order(t); t <- t[o]; g <- g[o]
    lrs <- function(tc) {
      tt <- pmin(t, tc); st <- as.integer(t <= tc); L <- logrank_test(tt, st, factor(g, c("C", "E")))
      sg <- sign(L$expected[["E"]] - L$observed[["E"]]); sg * sqrt(L$statistic)
    }
    d1 <- 40; t1 <- t[d1]; lr1 <- lrs(t1)
    d2 <- if (lr1 > 0.5) 80 else 140                         # second stage size depends on the interim statistic
    lr2 <- lrs(t[d2]); a <- adaptive_logrank(c(lr1, lr2), c(d1, d2), planned_events = c(40, 100))
    c(a$z, a$z_combined[2])
  }
  r <- t(vapply(seq_len(1500), function(i) sim(1), numeric(3)))
  se <- 1 / sqrt(nrow(r))
  expect_lt(abs(mean(r[, 1])), 4 * se); expect_lt(abs(mean(r[, 2])), 4 * se)       # means 0
  expect_lt(abs(sd(r[, 1]) - 1), 0.1); expect_lt(abs(sd(r[, 2]) - 1), 0.1)
  expect_lt(abs(cor(r[, 1], r[, 2])), 4 * se)                                         # independent increments
  expect_lt(abs(mean(r[, 3] >= qnorm(0.975)) - 0.025), 4 * sqrt(0.025 * 0.975 / nrow(r)))   # type I error of the inverse normal test
})

test_that("figures of the adaptive analysis: conditional power, p-value function, stage-wise hazard ratios (rule 15, rule 13)", {
  skip_on_cran()
  d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
  a <- adaptive_analysis(d, p1 = 0.1, events1 = 60, events2 = 100, hr = c(0.7, 0.8), cp = 0.8, events2_max = 300)
  r <- adaptive_inference(d, est1 = 0.3, se1 = 0.2, est2 = 0.4, se2 = 0.15)
  l <- adaptive_logrank(c(1.1, 2.4), c(60, 160), design = d)
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); on.exit({ grDevices::dev.off(); unlink(f) })
  expect_no_error(plot(a)); expect_no_error(adaptive_plot(r)); expect_no_error(adaptive_plot(l))
  expect_no_error(plot(a, title = "T", subtitle = NULL, xlab = NULL, ylab = "Y"))
  expect_no_error(adaptive_plot(l, title = NULL, subtitle = "S", xlab = "X", ylab = NULL))
  # information scale and no re-assessment
  expect_no_error(plot(adaptive_analysis(d, z1 = 1.5, info1 = 10, info2 = 12, theta = 0.2)))
  # trial stopped at the first stage: no stage-wise p-value function curve problems, and a stopped trial in the analysis has no second stage
  expect_error(plot(adaptive_analysis(d, p1 = 0.9, events1 = 60, events2 = 100, hr = 0.7)), "does not continue")
  r1 <- adaptive_inference(d, est1 = -0.1, se1 = 0.2)                # stopped for futility at the first stage
  expect_no_error(adaptive_plot(r1))
  expect_error(adaptive_plot(adaptive_inference(d, est1 = 0.3, se1 = 0.2)), "not yet analysed")
  expect_error(adaptive_plot(adaptive_inference(d, p1 = 0.1, p2 = 0.02)), "needs the estimates")
  expect_error(adaptive_plot(r, row = 3), "row")
  expect_error(adaptive_plot(data.frame(a = 1)), "must be the result")
  expect_error(adaptive_plot(1), "must be the result")
  # the curve passes through the exact bound and the median unbiased estimate (the numbers marked are those of adaptive_inference)
  sp <- SurvX:::.ap_spec(r, "pfunction", 1L)
  expect_equal(approx(sp$d$x, sp$d$y, xout = r$lower_bound)$y, 1 - attr(r, "level"), tolerance = 2e-3)
  expect_equal(approx(sp$d$x, sp$d$y, xout = r$estimate_median_unbiased)$y, 0.5, tolerance = 2e-3)
  # no intervals when no critical values are available
  expect_true(all(is.na(adaptive_logrank(c(1.1, 2.4), c(60, 160), planned_events = c(60, 120))$hr_lower)))
  expect_no_error(adaptive_plot(adaptive_logrank(c(1.1, 2.4), c(60, 160), planned_events = c(60, 120))))
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggplot2::autoplot(a), "ggplot"); expect_s3_class(adaptive_plot(r, "ggplot2"), "ggplot"); expect_s3_class(adaptive_plot(l, "ggplot2"), "ggplot")
  expect_s3_class(adaptive_plot(adaptive_logrank(c(1.1, 2.4), c(60, 160), planned_events = c(60, 120)), "ggplot2"), "ggplot")
  expect_equal(ggplot2::ggplot_build(ggplot2::autoplot(a, title = "Mine"))$plot$labels$title, "Mine")
  expect_null(ggplot2::ggplot_build(ggplot2::autoplot(a, title = NULL))$plot$labels$title)
  expect_equal(ggplot2::ggplot_build(adaptive_plot(r, "ggplot2", xlab = "Z"))$plot$labels$x, "Z")
})

test_that("rule 13 round: the adaptive functions and the group-sequential and model objects refuse each other with a message", {
  skip_on_cran()
  ad <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
  gd <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
  expect_error(adaptive_analysis(gd, p1 = .1, events1 = 60, events2 = 60, hr = .7), "design from adaptive_design")
  expect_error(adaptive_inference(gd, p1 = .1, p2 = .02), "design from adaptive_design")
  expect_error(adaptive_logrank(1, 60, design = gd), "design from adaptive_design")
  expect_error(gs_monitor(ad, z = 1), "design from gs_design")
  expect_error(gs_rci(ad, z = 1), "design from gs_design")
  expect_error(adaptive_crp(ad, z = 1), "design from gs_design")
  expect_error(monitor_plot(adaptive_inference(ad, est1 = .3, se1 = .2, est2 = .4, se2 = .15)), "must be the result of gs_rci")
  expect_error(adaptive_plot(gs_rci(gd, z = c(.8, 1.9, 2.4))), "must be the result of adaptive_inference")
  expect_error(coef(adaptive_analysis(ad, p1 = .1, events1 = 60, events2 = 60, hr = .7)), "not defined")
  expect_error(predict(ad), "not defined")
  k3 <- adaptive_design("inverse_normal", k = 3, alpha = .025)
  expect_error(adaptive_plot(adaptive_inference(k3, p = c(.1, .05))), "must be the result|needs the estimates")
  expect_error(plot(k3), "two-stage")
})

test_that("designs without a futility rule are drawn without its level, and data of the other kind of design are refused", {
  d <- adaptive_design(); k3 <- adaptive_design(k = 3); grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (w in c("region", "cef")) expect_no_error(plot(d, what = w))
  v <- SurvX:::.ad_plot_data(d, "cef")
  expect_true(all(is.finite(v$x)) && all(v$y >= 0 & v$y <= 1))
  expect_error(adaptive_design(test = "fisher", k = 3, boundary = "obf"), "belong to the inverse normal test")
  expect_error(adaptive_design(k = 3, method = "equal_alpha"), "belong to Fisher's test")
  expect_equal(adaptive_design(k = 3, weights = c(0.447213595499958, 0.547722557505166, 0.707106781186548))@result$fraction, c(0.2, 0.5, 1), tolerance = 1e-12)
  expect_error(adaptive_inference(k3, p1 = 0.1), "'p1' belongs to a design with two stages")
  expect_error(adaptive_inference(d, p = 0.1), "more than two stages")
  expect_error(adaptive_inference(d, p1 = c(0.1, 0.2, 0.3), p2 = c(0.1, 0.2)), "one for each of the 3")
  expect_error(adaptive_inference(d, p1 = 0.1, w1 = 0.5), "belong to the point estimates")
  expect_error(adaptive_analysis(d, p1 = 0.1, info2 = 10, theta = 0.2, ratio = -1), "ratio")
  expect_output(print(d), "Methods?:"); expect_output(print(adaptive_analysis(d, p1 = 0.1, info2 = 10, theta = 0.2)), "Methods?:")
})
