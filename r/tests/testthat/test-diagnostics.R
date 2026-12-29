# residuals, ph_test and dist_plot

sim_cont <- function(n = 300, seed = 21) {
  set.seed(seed)
  x <- rbinom(n, 1, 0.5); z <- rnorm(n)
  t <- rweibull(n, ifelse(x == 1, 0.8, 1.4), 3 * exp(0.3 * z)); cens <- runif(n, 0, 7)
  data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x, z = z)
}

test_that("Cox residuals agree with survival (Breslow, no ties)", {
  skip_if_not_installed("survival")
  d <- sim_cont()
  expect_identical(anyDuplicated(d$time), 0L)
  f <- cox(Event(time, status) ~ x + z, d, ties = "breslow")
  r <- survival::coxph(survival::Surv(time, status) ~ x + z, d, ties = "breslow")
  expect_close(residuals(f), residuals(r, "martingale"), 1e-6)
  expect_close(residuals(f, "deviance"), residuals(r, "deviance"), 1e-6)
  expect_close(residuals(f, "coxsnell"), d$status - residuals(r, "martingale"), 1e-6)
  expect_close(residuals(f, "schoenfeld"), residuals(r, "schoenfeld"), 1e-6)
  expect_close(residuals(f, "scaledsch"), residuals(r, "scaledsch"), 1e-6)
  # martingale residuals sum to zero
  expect_lt(abs(sum(residuals(f))), 1e-8)
})

test_that("martingale residuals with tied times agree with survival (Breslow)", {
  skip_if_not_installed("survival")
  d <- sim_cont(); d$time <- round(d$time, 1) + 0.1
  f <- cox(Event(time, status) ~ x + z, d, ties = "breslow")
  r <- survival::coxph(survival::Surv(time, status) ~ x + z, d, ties = "breslow")
  expect_close(residuals(f), residuals(r, "martingale"), 1e-6)
})

test_that("ph_test() agrees with survival::cox.zph", {
  skip_if_not_installed("survival")
  d <- sim_cont()
  f <- cox(Event(time, status) ~ x + z, d, ties = "breslow")
  r <- survival::coxph(survival::Surv(time, status) ~ x + z, d, ties = "breslow")
  for (tr in c("identity", "log", "km", "rank")) {
    ours <- ph_test(f, transform = tr)@tests[[1]]$table
    ref <- survival::cox.zph(r, transform = tr, terms = FALSE)$table
    expect_close(ours$chisq, ref[, "chisq"], 1e-5)
    expect_close(ours$p, ref[, "p"], 1e-5)
  }
  pt <- ph_test(f)
  expect_lt(pt@tests[[1]]$table["x", "p"], 0.05)        # x has non-proportional hazards
  expect_output(print(pt), "Reading: the effect of x")
  with_null_device(expect_silent(plot(pt)))
})

test_that("cause-specific residuals and tests use the cause-specific events", {
  skip_if_not_installed("survival")
  d <- sim_cr(300, 5)
  f <- csc(Event(time, status) ~ x + z, d, ties = "breslow")
  r <- survival::coxph(survival::Surv(time, status == 2) ~ x + z, d, ties = "breslow")
  expect_close(residuals(f)$cause2, residuals(r, "martingale"), 1e-6)
  pt <- ph_test(f, transform = "identity")
  expect_length(pt@tests, 2L)
  expect_identical(nrow(pt@table), 6L)
  expect_close(pt@tests[[2]]$table$chisq, survival::cox.zph(r, transform = "identity", terms = FALSE)$table[, "chisq"], 1e-5)
  expect_error(ph_test(csc(Event(time, status) ~ x, d, baseline = "weibull")), "Cox baseline")
})

test_that("parametric residuals: Cox-Snell is the fitted cumulative hazard", {
  d <- sim_cont()
  f <- parsurv(Event(time, status) ~ x + z, d, baseline = "weibull")
  cs <- residuals(f, "coxsnell")
  sh <- exp(coef(f)[4]); eta <- coef(f)[1] + coef(f)[2] * d$x + coef(f)[3] * d$z
  expect_close(cs, exp(eta) * d$time^sh, 1e-8)
  expect_close(residuals(f), d$status - cs, 1e-10)
  g <- csc(Event(time, status) ~ x, sim_cr(), baseline = "exponential")
  expect_length(residuals(g, "deviance"), 2L)
})

test_that("dist_plot() draws for formulas and fitted models", {
  d <- sim_cont()
  with_null_device({
    expect_s3_class(dist_plot(Event(time, status) ~ x, d), "data.frame")
    expect_s3_class(dist_plot(parsurv(Event(time, status) ~ x, d)), "data.frame")
    expect_s3_class(dist_plot(cox(Event(time, status) ~ x, d)), "data.frame")
    expect_s3_class(dist_plot(csc(Event(time, status) ~ x, sim_cr(), baseline = "weibull"), cause = 2), "data.frame")
  })
  expect_error(dist_plot(1), "formula or a model")
})

test_that("printed models carry Reading and Fit lines", {
  d <- sim_cr(400, 2)
  expect_output(print(cox(Event(time, dead) ~ x + z, d)), "Fit: log partial likelihood")
  expect_output(print(fg(Event(time, status) ~ x + z, d)), "Reading")
  expect_output(print(csc(Event(time, status) ~ x + z, d)), "Reading")
})

test_that("every result names its sources", {
  d <- sim_cr(200, 8)
  f <- cox(Event(time, dead) ~ x, d)
  expect_output(print(f), "Methods: Cox \\(1972\\); Efron \\(1977\\)")
  expect_output(print(cox(Event(time, dead) ~ x, d, ties = "breslow")), "Breslow \\(1974\\)")
  expect_output(print(fg(Event(time, status) ~ x, d)), "Fine & Gray \\(1999\\)")
  expect_output(print(csc(Event(time, status) ~ x, d)), "Prentice et al. \\(1978\\)")
  expect_output(print(km(Event(time, dead) ~ x, d)), "Kaplan & Meier")
  expect_output(print(aj(Event(time, status) ~ 1, d)), "Aalen & Johansen")
  g <- parsurv(Event(time, dead) ~ x, d, baseline = "gengamma")
  expect_output(print(g), "Prentice \\(1974\\)")
  r <- sx_references(f)
  expect_true(any(grepl("Regression models and life-tables", r)))
  expect_output(print(sx_references("brier_score")), "Graf E")
  expect_error(sx_references("nothing"), "no references")
  expect_gt(length(suppressWarnings(capture.output(print(all <- sx_references())))), 100)
})

test_that("Efron residuals with tied times agree with survival", {
  skip_if_not_installed("survival")
  d <- sim_cont(); d$time <- round(d$time, 1) + 0.1
  expect_gt(anyDuplicated(d$time), 0L)
  f <- cox(Event(time, status) ~ x + z, d)
  r <- survival::coxph(survival::Surv(time, status) ~ x + z, d)
  expect_close(residuals(f), unname(residuals(r, "martingale")), 1e-6)
  expect_close(residuals(f, "deviance"), unname(residuals(r, "deviance")), 1e-6)
  expect_close(residuals(f, "scaledsch"), unname(residuals(r, "scaledsch")), 1e-6)
  expect_lt(abs(sum(residuals(f))), 1e-8)                    # Efron martingale residuals sum to zero
  fs <- cox(Event(time, status) ~ x + z + strata(g), transform(d, g = rep(1:2, length.out = nrow(d))))
  rs <- survival::coxph(survival::Surv(time, status) ~ x + z + strata(g), transform(d, g = rep(1:2, length.out = nrow(d))))
  expect_close(residuals(fs), unname(residuals(rs, "martingale")), 1e-6)
})

test_that("the Event class does not clash with other packages (timereg)", {
  skip_if_not_installed("timereg")
  loadNamespace("timereg")
  d <- sim_cont(); d$x[1:3] <- NA
  f <- cox(Event(time, status) ~ x + z, d)
  expect_identical(f@n, nrow(d) - 3L)
  expect_s3_class(Event(1:3, c(1, 0, 1))[1:2], "SurvXEvent")
})

test_that("dist_plot(): the estimate by hand, delayed entry, groups without a curve and refused calls", {
  set.seed(6); n <- 90L
  d <- data.frame(time = round(stats::rexp(n), 2) + 0.01, status = rep_len(c(1L, 2L, 0L), n), g = rep_len(c("a", "a", "b"), n), x = stats::rnorm(n)); d$entry <- d$time * stats::runif(n, 0.1, 0.6)
  d$any <- as.integer(d$status > 0L); d$none <- 0L; d$few <- ifelse(d$g == "a", d$any, 0L)
  with_null_device({
    for (engine in c("base", "ggplot2")) expect_no_error(dist_plot(Event(time, status, entry = entry) ~ g, d, cause = 1, engine = engine))
    p <- dist_plot(Event(time, any, entry = entry) ~ 1, d)
    at <- sort(unique(d$time[d$any == 1L])); H <- cumsum(vapply(at, function(t) sum(d$time == t & d$any == 1L) / sum(d$time >= t & d$entry < t), 0))
    expect_equal(p$time, at); expect_equal(p$H, H, tolerance = 1e-12); expect_equal(p$S, exp(-H), tolerance = 1e-12)
    m <- csc(Event(time, status) ~ x, d); r <- residuals(m, type = "coxsnell")[[2L]]
    expect_equal(dist_plot(m, cause = 2)$residual, sort(unique(r[d$status == 2L])), tolerance = 1e-12)
    # two subjects with the same covariate, an event and a later censoring before the next event: the same residual but for rounding
    e <- data.frame(time = c(1, 2, 3, 3.5, 5, 6, 7, 8), status = c(1L, 1L, 1L, 0L, 1L, 1L, 0L, 1L), x = c(0.3, 1.1, 0.7, 0.7, 0.1, -0.4, 0.2, 0.9))
    r <- residuals(cox(Event(time, status) ~ x, e), type = "coxsnell"); expect_equal(r[3L], r[4L], tolerance = 1e-12)
    p <- dist_plot(cox(Event(time, status) ~ x, e)); u <- signif(r, 10)
    expect_equal(p$cumhaz, cumsum(vapply(sort(unique(u[e$status == 1L])), function(t) sum(u == t & e$status == 1L) / sum(u >= t), 0)), tolerance = 1e-12)
    expect_warning(q <- dist_plot(Event(time, few) ~ g, d), "left out: b"); expect_equal(unique(q$group), "a")
    cx <- cox(Event(time, any) ~ x, d)
    for (engine in c("base", "ggplot2")) {
      expect_error(dist_plot(Event(time, none) ~ 1, d, engine = engine), "no events"); expect_error(dist_plot(Event(time, status) ~ 1, d, cause = 5, engine = engine), "no event of cause 5")
      expect_error(dist_plot(Event(time, any) ~ x, d, engine = engine), "continuous variable"); expect_error(dist_plot(m, cause = 3, engine = engine), "one of 1 to 2")
      expect_error(dist_plot(cx, cause = 2, engine = engine), "cause must be 1"); expect_error(dist_plot(cx, d, engine = engine), "with a formula only")
      expect_error(dist_plot(Event(no_such_time, any) ~ 1, engine = engine), "data is not given")
    }
  })
})

test_that("ph_test(): invariance, entry with strata against survival, and data that allow no test", {
  set.seed(5); n <- 300
  d <- data.frame(x = rnorm(n), g = rbinom(n, 1, 0.5), s = sample(3, n, TRUE), time = rexp(n), status = sample(0:2, n, TRUE))
  d$e <- d$time * runif(n, 0, 0.8)
  p <- function(f) ph_test(f)@table$p
  f1 <- Event(time, status == 1) ~ x + g; f2 <- Event(time, status) ~ x + g
  for (D in list(transform(d, x = x + 1e8), transform(d, x = x * 1e8), transform(d, time = time * 1e9))) {
    expect_equal(p(cox(f1, D)), p(cox(f1, d)), tolerance = 1e-6)
    expect_equal(p(csc(f2, D)), p(csc(f2, d)), tolerance = 1e-6)
    expect_equal(p(fg(f2, D)), p(fg(f2, d)), tolerance = 1e-5)
  }
  for (tr in c("km", "rank", "identity", "log")) {
    z <- survival::cox.zph(survival::coxph(survival::Surv(e, time, status == 1) ~ x + g + strata(s), d), transform = tr)$table
    expect_equal(ph_test(cox(Event(time, status == 1, entry = e) ~ x + g + strata(s), d), tr)@table$chisq, unname(z[, 1]), tolerance = 1e-7)
  }
  one <- transform(d, time = ifelse(status == 1, 0.5, time))
  expect_error(ph_test(cox(f1, one)), "all events are at one time")
  expect_error(ph_test(fg(f2, one)), "all events are at one time")
  expect_warning(r <- ph_test(csc(f2, one)), "cause 1 cannot be tested: all events are at one time")
  expect_true(all(is.na(r@tests[[1]]$table$p))); expect_true(all(is.finite(r@tests[[2]]$table$p)))
  expect_output(print(r), "Not tested: all events are at one time")
  pdf(NULL); on.exit(dev.off())
  expect_error(plot(r, cause = 1), "cause 1 was not tested"); expect_error(plot(r, cause = 5), "one of the tested causes \\(1, 2\\)")
  expect_silent(plot(r, cause = 2))
  expect_error(plot(r, cause = 2, var = "zz"), "var must name covariates of the model: x, g")
  expect_error(ph_test(suppressWarnings(cox(f1, d, max_iter = 1))), "did not converge")
  sep <- transform(d, status = ifelse(g == 1 & status == 1, 0L, status))
  expect_warning(ph_test(suppressWarnings(fg(f2, sep))), "diverg")
  expect_warning(ph_test(suppressWarnings(cox(f1, sep))), "diverg")
})
