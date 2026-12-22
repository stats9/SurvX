# Argument values that were accepted without a message although they have no meaning (validation suite, stage "arguments",
# 2026-12-21): each is refused with a message that names the argument.
test_that("values without a meaning are refused", {
  d <- sim_surv(n = 150, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  d$x <- stats::rnorm(nrow(d))
  fm <- Event(time, status) ~ x
  f <- csc(fm, d)
  expect_error(cif_data(f, cause = 7), "cause must be a whole number from 1 to 2")
  expect_error(cif_data(f, cause = c(1, 3)), "from 1 to 2")
  expect_error(cif_data(f, times = -1), "non-negative")
  expect_error(aj(fm, data = d, seed = 2.5), "whole number")
  expect_error(directcif(fm, d, cause = 1, link = -1), "numeric link")
  fc <- cox(Event(time, status == 1) ~ x + tt(x), d, tt = function(t) log(t))
  expect_error(tt_effect(fc, times = 0), "positive")
  expect_error(tt_effect(fc, times = -1), "non-negative")
  expect_error(model_guide(Event(time, status == 1) ~ x, d, goal = "prediction", estimand = "zzz", seed = 1, rng = "core"), "should be one of")
  m <- cox(Event(time, status == 1) ~ x, d)
  expect_error(time_effects(m, max_rows = 0), "max_rows")
  expect_error(model_scan(Event(time, status) ~ x, d, horizon = -1, folds = 3, seed = 1, rng = "core"), "horizon")
  rf <- rforest(Event(time, status == 1) ~ x, d, ntree = 5, seed = 1, rng = "core")
  expect_error(partial_dependence(rf, variable = "x", cause = -1), "cause")
})

test_that("an argument that takes words is refused a number, with the words in the message", {
  d <- sim_surv(n = 100, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2)), seed = 1, rng = "core")@data
  expect_error(km(Event(time, status) ~ 1, d, band = TRUE), "band must be one of")
  expect_error(cox(Event(time, status) ~ 1, d, ties = 1), "ties must be one of")
})

test_that("data, colours, counts and times with no meaning are refused", {
  d <- sim_surv(n = 100, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  set.seed(3); d$x <- stats::rnorm(nrow(d)); d$g <- factor(rep(c("a", "b"), length.out = nrow(d)))
  d$r <- pmin(d$time / 8, 0.9)
  expect_error(decision_curve(list(a = d$r), time = d$time, status = 2.5, t = 2), "status")
  expect_error(decision_curve(list(a = d$r), time = d$time, status = TRUE, t = 2), "one for each element of time")
  expect_error(decision_curve(list(a = d$r), time = d$time, status = factor(d$status), t = 2), "status must be whole numbers")
  expect_error(cindex(d$r, d$time, d$status, times = 2), "numeric score")
  expect_error(cindex(d$r, d$time, d$status, newdata = d), "numeric score")
  f <- csc(Event(time, status) ~ x, d)
  expect_error(cif_plot(f, mark.times = "zzz"), "mark.times")
  expect_error(cif_plot(f, col = Inf), "colours")
  expect_error(cif_plot(f, col = "notacolour"), "colours")
  expect_error(directcif(Event(time, status) ~ x, d, cause = 1, estimation = "weighted", censoring_grid = TRUE), "whole number")
  expect_error(directcif(Event(time, status) ~ x, d, cause = 1, estimation = "weighted", censoring_grid = Inf), "whole number")
  expect_error(cif_data(f, B = TRUE), "whole number")
  expect_error(hazard_np(Event(time, status == 1) ~ g, d, grid = 2.5), "whole number")
})

test_that("tau, sides, ratio, rng, link, baseline and truth with no meaning are refused", {
  d <- sim_surv(n = 100, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  set.seed(3); d$x <- stats::rnorm(nrow(d))
  expect_error(cindex(d$x, d$time, d$status, tau = -1), "tau must be positive")
  expect_error(cindex(d$x, d$time, d$status, tau = TRUE), "tau must be positive")
  expect_error(gs_design(hr = 0.7, power = 0.9, k = 3, sides = TRUE), "sides must be 1 or 2")
  expect_error(power_surv(n = 100, hr = 0.7, followup = 2, survival = 0.3, ratio = -1), "ratio")
  expect_error(km(Event(time, status) ~ 1, d, rng = "zzz"), "rng must be")
  expect_error(directcif(Event(time, status) ~ x, d, link = c(0, 1, 2)), "one per cause")
  expect_error(directcif(Event(time, status) ~ x, d, baseline = c("weibull", "gompertz", "weibull")), "one per cause")
  expect_error(sim_study(list(a = list(n = 40, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1)))),
                         list(k = list(fit = "km", formula = Event(time, status) ~ 1)), nrep = 2, truth = "zzz", seed = 1, rng = "core"), "truth must be")
})

test_that("by, cause, times, truth_at and tol with no meaning are refused", {
  d <- sim_surv(n = 120, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  set.seed(3); d$x <- stats::rnorm(nrow(d))
  m <- cox(Event(time, status == 1) ~ x, d)
  expect_error(term_value(m, drop = "x", by = "zzz"), "by must be")
  expect_error(model_guide(Event(time, status == 1) ~ x, d, goal = "prediction", times = c(0, 1)), "times must be positive")
  expect_error(cox(Event(time, status == 1) ~ x, d, tol = 2.5), "tol must be")
  expect_error(sim_study(list(a = list(n = 40, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1)))),
                         list(k = list(fit = "km", formula = Event(time, status) ~ 1)), nrep = 2, truth_at = "zzz", seed = 1, rng = "core"), "truth_at")
  rf <- rforest(Event(time, status == 1) ~ x, d, ntree = 5, seed = 1, rng = "core")
  expect_error(partial_dependence(rf, variable = "x", cause = c(1, 2)), "one whole number")
})

test_that("cause.names with no meaning are refused", {
  d <- sim_surv(n = 100, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  set.seed(3); d$x <- stats::rnorm(nrow(d))
  f <- csc(Event(time, status) ~ x, d)
  expect_error(cif_plot(f, cause.names = NA), "cause.names")
  expect_error(cif_plot(f, cause.names = list()), "cause.names")
  expect_error(cif_plot(f, cause.names = data.frame()), "cause.names")
})
