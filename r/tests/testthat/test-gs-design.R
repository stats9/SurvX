# gs_design(), sample_size_surv(design = ), power_surv(design = ) (R8b, stage S7); oracles rpact and gsDesign (skipped when absent).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

test_that("events, subjects, calendar times and expected events agree with rpact", {
  skip_if_not_installed("rpact")
  lam <- log(2) / 12
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, survival = list(rate = lam), accrual = 12, followup = 18)
  des <- suppressWarnings(rpact::getDesignGroupSequential(kMax = 3, alpha = 0.05, beta = 0.1, sided = 1, typeOfDesign = "asOF",
                                                        informationRates = (1:3) / 3))
  ss <- suppressWarnings(rpact::getSampleSizeSurvival(des, hazardRatio = 0.7, lambda2 = lam, accrualTime = c(0, 12), followUpTime = 18,
                                                      accountForObservationTimes = TRUE))
  expect_lt(max(abs(d@table$events - ss$eventsPerStage[, 1])), 1e-3)
  expect_equal(d@result$n_total, ss$maxNumberOfSubjects, tolerance = 1e-6)
  expect_lt(max(abs(d@table$time - ss$analysisTime[, 1])), 1e-4)
  expect_lt(max(abs(d@table$z_efficacy - des$criticalValues)), 1e-5)
  expect_equal(d@result$expected_h1[["events"]], ss$expectedEventsH1, tolerance = 1e-6)
  expect_equal(d@result$expected_h0[["events"]], ss$expectedEventsH0, tolerance = 1e-5)
})

test_that("maximum information agrees with gsDesign", {
  skip_if_not_installed("gsDesign")
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3)
  g <- gsDesign::gsDesign(k = 3, test.type = 1, alpha = 0.05, beta = 0.1, delta = -log(0.7), sfu = gsDesign::sfLDOF)
  expect_equal(d@result$max_information, g$n.I[3] * log(0.7)^2 / log(0.7)^2, tolerance = 1e-5)
  gb <- gsDesign::gsDesign(k = 3, test.type = 3, alpha = 0.05, beta = 0.1, delta = -log(0.7), sfu = gsDesign::sfLDOF, sfl = gsDesign::sfHSD, sflpar = -2)
  db <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, futility = "binding")
  expect_equal(db@result$max_information, gb$n.I[3], tolerance = 3e-4)
  expect_lt(max(abs(db@table$z_futility - gb$lower$bound)), 3e-3)
})

test_that("designs are consistent: type I error, power, information, events", {
  for (ft in c("none", "non_binding", "binding")) {
    d <- gs_design(hr = 0.65, power = 0.85, alpha = 0.05, sides = 1, k = 4, futility = ft, survival = 0.08, accrual = 2, followup = 4)
    expect_equal(d@result$alpha_achieved, 0.05, tolerance = 1e-5, info = ft)
    expect_equal(d@result$power_achieved, 0.85, tolerance = 1e-5, info = ft)
    expect_equal(d@table$events, d@table$information * 4, tolerance = 1e-12)               # q = 1/2: I = d / 4
    expect_true(all(diff(d@table$time) > 0)); expect_true(all(diff(d@table$subjects) >= 0))
    expect_equal(sum(d@result$stop_h1), 1, tolerance = 1e-6); expect_equal(sum(d@result$stop_h0), 1, tolerance = 1e-6)
    expect_lte(d@result$expected_h1[["events"]], d@result$events_final + 1e-8)
  }
  d2 <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3, futility = "inner_wedge")
  expect_equal(d2@result$alpha_achieved, 0.05, tolerance = 1e-4)
  expect_equal(d2@result$power_achieved, 0.9, tolerance = 2e-3)
  s <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 1)                    # one analysis: the fixed design
  expect_equal(s@result$max_information, s@result$fixed_information, tolerance = 1e-6)
  expect_equal(s@result$inflation, 1, tolerance = 1e-6)
  ni <- gs_design(hr = 1, power = 0.8, alpha = 0.05, sides = 1, k = 3, margin = 1.3)       # non-inferiority at equal hazards
  expect_equal(ni@result$drift, log(1.3), tolerance = 1e-12)
  expect_equal(ni@table$hr_efficacy[3], 1.3 * exp(-ni@table$z_efficacy[3] / sqrt(ni@table$information[3])), tolerance = 1e-12)
  q <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, ratio = 2)         # allocation 2:1
  expect_equal(q@table$events, q@table$information / (2 / 3 * 1 / 3), tolerance = 1e-12)
})

test_that("sample_size_surv(design = ) and power_surv(design = ) use the planned boundaries", {
  d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, survival = log(2) / 12, accrual = 12, followup = 18)
  p <- power_surv(n = d@result$n_total, hr = 0.7, design = d)
  expect_equal(p@result$power_achieved, 0.9, tolerance = 1e-6); expect_identical(p@kind, "power")
  expect_lt(power_surv(n = 0.8 * d@result$n_total, hr = 0.7, design = d)@result$power_achieved, 0.9)
  expect_equal(power_surv(events = d@result$events_final, hr = 0.7, design = d)@result$power_achieved, 0.9, tolerance = 1e-6)
  s2 <- sample_size_surv(hr = 0.6, power = 0.8, design = d)
  expect_equal(s2@settings$hr, 0.6); expect_lt(s2@result$events_final, d@result$events_final)
  expect_equal(s2@result$power_achieved, 0.8, tolerance = 1e-5)
  expect_error(sample_size_surv(hr = 0.6, design = d, type = "cox"), "cannot be combined")
  expect_error(sample_size_surv(hr = 0.6, design = d, sides = 2), "differs from that of 'design'")
  expect_error(sample_size_surv(hr = 0.6, design = 1), "result of gs_design")
  expect_error(power_surv(n = 100, hr = 0.7, design = d, alpha = 0.1), "those of 'design'")
})

test_that("refusals name the argument", {
  expect_error(gs_design(hr = 1.2), "below 'margin'")
  expect_error(gs_design(hr = 0.7, sides = 2, margin = 1.2), "one-sided")
  expect_error(gs_design(hr = 0.7, sides = 2, futility = "binding"), "inner_wedge")
  expect_error(gs_design(hr = 0.7, sides = 1, futility = "inner_wedge"), "two-sided")
  expect_error(gs_design(hr = 0.7, timing = c(0.5, 0.4, 1)), "increasing")
  expect_error(gs_design(hr = 0.7, spending = "obf", spending_par = 1), "no parameter")
  expect_error(gs_design(hr = 0.7, survival = 0.1), "followup")
  expect_error(gs_design(hr = 0.7, accrual = 2), "with 'survival' only")
  expect_error(gs_design(hr = 0.7, k = 1, futility = "binding", sides = 1), "at least two")
})

test_that("plots draw for every design type, in both engines", {
  des <- list(gs_design(hr = 0.7, k = 3, sides = 1, survival = 0.1, accrual = 2, followup = 3),
              gs_design(hr = 0.7, k = 3, sides = 2),
              gs_design(hr = 0.7, k = 3, sides = 1, futility = "binding"),
              gs_design(hr = 0.7, k = 3, sides = 1, futility = "non_binding"),
              gs_design(hr = 0.7, k = 3, sides = 2, futility = "inner_wedge"),
              gs_design(hr = 0.7, k = 1, sides = 2))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (x in des) for (w in c("z", "p", "hr", "spending")) {
    expect_no_error(plot(x, what = w))
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(x, what = w), "ggplot")
  }
  expect_no_error(plot(des[[1L]], what = "z", x_axis = "time"))
  expect_error(plot(des[[2L]], x_axis = "time"), "needs a design with 'survival'")
  # crossing probabilities, expected size and calendar-time layout (project rule 15)
  for (x in des) for (w in c("crossing", "expected")) {
    expect_no_error(plot(x, what = w))
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(x, what = w), "ggplot")
  }
  expect_no_error(plot(des[[1L]], what = "timeline"))
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(des[[1L]], what = "timeline"), "ggplot")
  expect_error(plot(des[[2L]], what = "timeline"), "needs a design with 'survival'")
  # power against the final number of events: the planned design lies on the curve, power increases with the events
  for (dd in des) {
    pd <- .gs_power_data(dd)
    expect_true(all(diff(pd$power) > 0))
    expect_equal(approx(pd$events, pd$power, xout = pd$point[1L])$y, pd$point[2L], tolerance = 5e-3)
    expect_no_error(plot(dd, what = "power"))
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(dd, what = "power"), "ggplot")
  }
  expect_error(plot(gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 2), what = "power"), "equivalence design")
  # the texts of every figure can be replaced or removed (project rule 15)
  for (w in c("z", "p", "hr", "spending", "crossing", "expected", "timeline")) {
    expect_no_error(plot(des[[1L]], what = w, title = NULL, subtitle = NULL, xlab = "my x", ylab = NULL))
    expect_no_error(plot(des[[1L]], what = w, title = "my title"))
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      g <- ggplot2::autoplot(des[[1L]], what = w, title = "my title", subtitle = NULL, xlab = "my x", ylab = NULL)
      expect_equal(g$labels$title, "my title"); expect_null(g$labels$subtitle); expect_equal(g$labels$x, "my x")
      expect_null(ggplot2::autoplot(des[[1L]], what = w, title = NULL)$labels$title)
    }
  }
  # the probabilities drawn add up to the probability of stopping stored in the result
  cd <- SurvX:::.gs_cross_data(des[[3L]])
  expect_equal(sum(cd$prob[cd$scenario == "Alternative"]), sum(des[[3L]]@result$stop_h1), tolerance = 1e-10)
  expect_equal(sum(cd$prob[cd$scenario == "Null hypothesis"]), sum(des[[3L]]@result$stop_h0), tolerance = 1e-10)
})

test_that("print and summary run; other generics stop with a message", {
  d <- gs_design(hr = 0.7, power = 0.9, k = 3, survival = 0.1, accrual = 2, followup = 3)
  expect_output(print(d), "group-sequential")
  expect_output(summary(d), "Probability of stopping")
  expect_s3_class(as.data.frame(d), "data.frame")
  expect_error(coef(d), "is not defined for the result of gs_design")
  expect_error(predict(d), "is not defined for the result of gs_design")
})

test_that("fixed boundary families: Pocock, O'Brien-Fleming, Wang-Tsiatis and Haybittle-Peto", {
  # constants reproduced by gsDesign 3.11.0 (validation/gs_design/oracle_fixed.R): Pocock K = 4 two-sided 0.05, O'Brien-Fleming K = 4
  p <- gs_design(hr = 0.7, k = 4, sides = 2, boundary = "pocock")
  expect_equal(as.data.frame(p)$z_efficacy, rep(2.3613, 4), tolerance = 1e-4)
  o <- gs_design(hr = 0.7, k = 4, sides = 2, boundary = "obf")
  expect_equal(as.data.frame(o)$z_efficacy, c(4.0486, 2.8628, 2.3375, 2.0243), tolerance = 1e-4)
  # Wang-Tsiatis with Delta = 0 is O'Brien-Fleming and with 0.5 Pocock
  expect_equal(gs_design(hr = 0.7, k = 4, boundary = "wang_tsiatis", boundary_par = 0)@result$max_information,
               gs_design(hr = 0.7, k = 4, boundary = "obf")@result$max_information, tolerance = 1e-8)
  expect_equal(gs_design(hr = 0.7, k = 4, boundary = "wang_tsiatis", boundary_par = 0.5)@result$max_information,
               gs_design(hr = 0.7, k = 4, boundary = "pocock")@result$max_information, tolerance = 1e-8)
  hp <- gs_design(hr = 0.7, k = 4, sides = 1, boundary = "haybittle_peto")
  expect_equal(as.data.frame(hp)$z_efficacy[1:3], rep(3, 3))
  for (d in list(p, o, hp)) {
    expect_equal(d@result$alpha_achieved, d@settings$alpha, tolerance = 1e-6)
    expect_equal(d@result$power_achieved, 0.9, tolerance = 1e-6)
  }
  # rpact (5.0.0) Haybittle-Peto, one-sided 0.025, K = 4: last boundary 1.9751 for K = 3 (checked in validation/gs_design/oracle_fixed.R)
  expect_equal(as.data.frame(gs_design(hr = 0.7, k = 3, alpha = 0.025, sides = 1, boundary = "haybittle_peto"))$z_efficacy[3], 1.9751, tolerance = 1e-4)
  # sample size and power with the family kept; the combinations without meaning stop with a message
  s <- sample_size_surv(hr = 0.6, design = hp)
  expect_equal(as.data.frame(s)$z_efficacy[1:3], rep(3, 3))
  expect_s3_class(power_surv(design = hp, hr = 0.7, events = 200), "SurvX::SurvXGSDesign")
  expect_error(gs_design(hr = 0.7, boundary = "pocock", spending = "hsd"), "boundary = \"spending\" only")
  expect_error(gs_design(hr = 0.7, boundary = "pocock", futility = "binding", sides = 1), "no futility rule")
  expect_error(gs_design(hr = 0.7, boundary = "wang_tsiatis"), "needs 'boundary_par'")
  expect_error(gs_design(hr = 0.7, boundary = "wang_tsiatis", boundary_par = 2), "between -0.5 and 0.5")
  expect_error(gs_design(hr = 0.7, boundary = "pocock", boundary_par = 1), "no parameter")
  expect_error(gs_design(hr = 0.7, boundary_par = 1), "fixed boundary family only")
  expect_error(gs_design(hr = 0.7, k = 1, boundary = "haybittle_peto"), "at least two")
  expect_error(plot(p, what = "spending"), "no spending function")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (w in c("z", "p", "hr")) { expect_no_error(plot(hp, what = w)); expect_no_error(plot(p, what = w)) }
  expect_output(print(hp), "Haybittle-Peto")
})

# ---- two-sided equivalence (Jennison and Turnbull 2025, sec. 7.4; extension to the log-rank statistic) ----------------------------
.eq_mc <- function(d, theta, n = 60000L, seed = 20261206L) {
  # independent simulation of the canonical process (Brownian motion in the information time), not using the recursion of the core
  set.seed(seed)
  tb <- d@table; K <- nrow(tb); I <- tb$information
  dI <- diff(c(0, I))
  B <- matrix(t(apply(matrix(stats::rnorm(n * K, 0, rep(sqrt(dI), each = n)), n, K), 1, cumsum)), n, K)
  Z <- (B + outer(rep(1, n), theta * I)) / outer(rep(1, n), sqrt(I))
  eq <- logical(n); done <- logical(n)
  for (k in seq_len(K)) {
    a <- abs(Z[, k])
    non <- !done & a >= tb$z_efficacy[k]
    yes <- !done & !non & (a < (if (K > 1L && k < K) tb$z_futility[k] else tb$z_efficacy[k]))
    eq[yes] <- TRUE; done <- done | non | yes
  }
  mean(eq)
}

test_that("an equivalence design is the inner-wedge design with the roles exchanged, and agrees with J&T sec. 7.4.2", {
  d <- gs_design(equivalence = 1.25, power = 0.95, alpha = 0.025, k = 4, spending = "obf", futility_spending = "obf")
  w <- gs_design(hr = 1 / 1.25, power = 0.975, alpha = 0.05, sides = 2, k = 4, futility = "inner_wedge", spending = "obf", futility_spending = "obf")
  expect_equal(d@table$z_efficacy, w@table$z_efficacy)
  expect_equal(d@table$z_futility, w@table$z_futility)
  expect_equal(d@result$max_information, w@result$max_information)
  # Jennison and Turnbull, sec. 7.4.2: fixed information 309.0 (alpha = 0.05 two-sided, power 0.975, margin log 1.25), inflation 1.041 for the power family
  expect_equal(d@result$fixed_information, 309.0, tolerance = 2e-3)
  expect_equal(d@result$inflation, 1.041, tolerance = 5e-3)
  expect_equal(d@result$producer_risk, 0.05, tolerance = 1e-6)
  expect_equal(d@result$consumer_risk, 0.025, tolerance = 1e-4)
  expect_equal(d@result$power_achieved, 0.95, tolerance = 1e-6)
  expect_equal(unname(d@settings$equiv), 1.25)
  # the equivalence limit of the first analysis is close to 0: equivalence cannot be declared at the first look (J&T: a1 < 0)
  expect_lt(d@table$z_futility[1], 1e-3)
  expect_equal(d@table$z_futility[4], d@table$z_efficacy[4], tolerance = 1e-6)
  # hazard-ratio limits of the estimate: equal to the Z limits divided by sqrt(information)
  expect_equal(d@table$hr_efficacy, exp(2 * d@table$z_efficacy / sqrt(d@table$events)), tolerance = 1e-8)
  expect_true(all(d@table$hr_futility >= 1 - 1e-4))
  expect_equal(d@table$hr_futility[4], d@table$hr_efficacy[4], tolerance = 1e-6)
})

test_that("an equivalence design has the stated error rates in an independent simulation of the canonical process", {
  d <- gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 3)
  p0 <- .eq_mc(d, 0); p1 <- .eq_mc(d, log(1.25)); p2 <- .eq_mc(d, -log(1.25))
  se <- function(p) sqrt(p * (1 - p) / 60000)
  expect_lt(abs(p0 - 0.9), 4 * se(0.9))
  expect_lt(abs(p1 - 0.05), 4 * se(0.05))
  expect_lt(abs(p2 - 0.05), 4 * se(0.05))
  expect_equal(d@result$consumer_risk, 0.05, tolerance = 1e-4)
  st <- d@result$stop_h0
  expect_equal(sum(st), 1, tolerance = 1e-6)
  expect_equal(sum(d@result$stop_h1), 1, tolerance = 1e-6)
  d1 <- gs_design(equivalence = 1.5, power = 0.8, alpha = 0.05, k = 1)
  expect_equal(d1@table$z_efficacy, stats::qnorm(1 - 0.2 / 2), tolerance = 1e-6)
  expect_lt(abs(.eq_mc(d1, 0) - 0.8), 4 * sqrt(0.16 / 60000))
})

test_that("an equivalence design with survival gives subjects for hazard ratio 1, and the messages are clear", {
  d <- gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 3, survival = list(median = 12), accrual = 12, followup = 18)
  expect_true(all(d@table$time <= d@table$time_null + 1e-8))
  expect_equal(d@table$time_null[3], 30, tolerance = 1e-6)
  expect_true(d@result$n_total > d@table$events[3])
  expect_output(print(d), "Equivalent when the hazard ratio lies between 0.8 and 1.25")
  expect_output(summary(d), "at_margin")
  expect_error(gs_design(equivalence = 1.25, hr = 0.8), "equal hazards")
  expect_error(gs_design(equivalence = 0.8), "above 1")
  expect_error(gs_design(equivalence = c(1.2, 1.3)), "above 1")
  expect_error(gs_design(equivalence = 1.25, sides = 1), "two-sided")
  expect_error(gs_design(equivalence = 1.25, margin = 1.1), "non-inferiority")
  expect_error(gs_design(equivalence = 1.25, futility = "binding"), "inner wedge")
  expect_error(gs_design(equivalence = 1.25, boundary = "pocock"), "error spending")
  expect_error(gs_design(), "'hr' is required")
  expect_error(sample_size_surv(hr = 0.8, design = d), "equivalence design")
  expect_error(power_surv(design = d, hr = 0.9, events = 300), "equivalence design")
})

test_that("the figures of an equivalence design draw in both engines and use the words of equivalence", {
  skip_if_not_installed("ggplot2")
  d <- gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 3, survival = list(median = 12), accrual = 12, followup = 18)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (w in c("z", "p", "hr", "spending", "crossing", "expected", "timeline")) {
    expect_no_error(plot(d, what = w))
    g <- ggplot2::autoplot(d, what = w)
    expect_s3_class(g, "ggplot")
  }
  g <- ggplot2::ggplot_build(ggplot2::autoplot(d, what = "z"))
  lab <- g$plot$scales$get_scales("colour")$labels
  expect_true("Equivalence boundary" %in% lab)
  expect_true(all(is.finite(.gs_legend_inset())))
})

test_that("every argument that is not given is that of the design, and what is ignored is refused", {
  d <- gs_design(hr = 0.7, k = 3, survival = 0.2, accrual = 2, followup = 3, loss = 0.05)
  p <- function(..., hr = 0.7) power_surv(design = d, n = 400, hr = hr, ...)
  expect_equal(as.data.frame(p(survival = 0.2)), as.data.frame(p()), tolerance = 1e-12)
  expect_error(p(hr = c(0.7, 0.8)), "'hr' must be one number")
  expect_error(p(hrr = 1), "unknown or unnamed arguments: hrr")
  expect_error(gs_design(k = 3), "'hr' is required")
  expect_error(power_surv(design = d, n = 400), "'hr' is required")
  expect_error(sample_size_surv(prob_event = 1), "'hr' is required")
  expect_error(gs_design(hr = 0.7, power = 0.02), "larger than the type I error")
  expect_error(sample_size_surv(hr = 0.7, power = 0.025, prob_event = 1), "larger than the type I error")
  expect_error(sample_size_surv(hr = 0.7, prob_event = 1, nsim = 1), "'nsim' must be a whole number")
  expect_error(sample_size_surv(hr = 0.7, prob_event = 1, intervals = 1.5), "'intervals' must be a whole number")
  expect_output(print(d), "Methods?:")
  expect_output(print(gs_design(hr = 0.7, k = 1)), "1 analysis")
})
