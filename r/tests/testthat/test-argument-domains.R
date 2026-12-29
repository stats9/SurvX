skip_on_cran()   # time on CRAN; the continuous integration runs every test file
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
  expect_error(model_guide(Event(time, status == 1) ~ x, d, goal = "prediction", estimand = "zzz", seed = 1, rng = "core"), "must be one of")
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

test_that("the methods of a fit refuse values with no meaning", {
  d <- sim_surv(n = 100, causes = list(a = list(baseline = "weibull", rate = 0.2, shape = 1.2),
                                       b = list(baseline = "weibull", rate = 0.1, shape = 1)), seed = 1, rng = "core")@data
  set.seed(3); d$x <- stats::rnorm(nrow(d)); d$z <- stats::rnorm(nrow(d)); d$g <- factor(rep(c("a", "b"), length.out = nrow(d))); d$id <- rep(1:20, length.out = nrow(d))
  nd <- d[1:3, ]
  one <- Event(time, status == 1) ~ x + z; two <- Event(time, status) ~ x + z
  fits <- list(cox = cox(one, d), fg = fg(two, d), parsurv = parsurv(one, d), csc = csc(two, d), csc_par = csc(two, d, baseline = "weibull"))
  for (f in fits) {
    for (bad in list(2.5, 0, 1, -1, Inf)) {
      expect_error(confint(f, level = bad), "level must be a number between 0 and 1")
      expect_error(summary(f, level = bad), "level must be a number between 0 and 1")
      expect_error(as.data.frame(f, level = bad), "level must be a number between 0 and 1")
    }
    for (bad in list("zzz", 0, 99, -99)) expect_error(confint(f, parm = bad), "parm: there is no coefficient")
    expect_error(confint(f, parm = character(0)), "parm chooses no coefficient")
    expect_error(predict(f, newdata = transform(nd, x = Inf), times = 1), "infinite values in 'x'")
  }
  expect_equal(confint(fits$cox, parm = -1), confint(fits$cox, parm = "z"))
  for (f in fits[c("fg", "parsurv", "csc_par")]) expect_error(predict(f, newdata = nd, times = 1, se = TRUE, level = 2.5), "level must be a number between 0 and 1")
  for (f in fits[c("csc", "csc_par")]) expect_error(predict(f, newdata = nd, times = 1, cause = 1.5), "cause must be a whole number")
  k <- km(Event(time, status == 1) ~ g, d); a <- aj(Event(time, status) ~ g, d)
  with_null_device({
    expect_error(plot(k, labels = 5), "labels must be texts")
    expect_error(plot(k, labels = "a"), "labels must have 2 elements")
    expect_error(plot(k, conf.int = "zzz"), "conf.int must be TRUE or FALSE")
    expect_error(plot(a, cause = 1.5), "cause must be a whole number")
    expect_error(plot(a, cause.names = "a"), "one name for each cause")
    expect_error(plot(a, cause.names = c("a", "a")), "differ from each other")
    expect_no_error(plot(a, cause = 2, cause.names = "Relapse"))
    expect_error(plot(fits$cox, newdata = nd, times = c(1, Inf)), "times must be finite")
    expect_error(plot(cox(Event(time, status == 1) ~ x + frailty(id), d), newdata = nd), "newdata is used only with")
  })
  expect_error(summary(k, times = -1), "non-negative")
  expect_error(cox(one, d, weights = rep(0, nrow(d))), "all weights are zero")
  expect_error(cox(one, d, tt = list(1)), "tt must be")
  expect_error(parsurv(one, d, init = "zzz"), "init must be finite numbers")
})

test_that("autoplot() refuses the same values as plot()", {
  skip_if_not_installed("ggplot2")
  set.seed(1); n <- 150; d <- data.frame(time = rexp(n), status = sample(0:2, n, TRUE), x = rnorm(n)); f <- Event(time, status) ~ x
  fits <- list(fg_path(f, d, select = "bic", nlambda = 5), pseudo_glm(f, d, times = 1), cifreg_binom(f, d, time = 1), cifreg_binom(f, transform(d, g = rep(1:2, 75)), time = 1, exposure = "g"), km(Event(time, status > 0) ~ 1, d),
               cif_coherent(fg(f, d), fg(f, d, cause = 2), newdata = d[1:2, ], times = 1, interval = FALSE))
  for (o in fits) {
    expect_error(ggplot2::autoplot(o, col = "nocolour"), "col must be colours", info = class(o)[1L])
    expect_error(ggplot2::autoplot(o, lwd = "a"), "lwd must be", info = class(o)[1L])
    expect_error(ggplot2::autoplot(o, lwd = -1), "lwd must be", info = class(o)[1L])
    expect_error(ggplot2::autoplot(o, title = 3), "title must be one text", info = class(o)[1L])
    expect_s3_class(ggplot2::autoplot(o, col = "red", lwd = 1, title = "t"), "ggplot")
  }
})

test_that("cindex(), decision_curve() and the measures at a time refuse an outcome that is none", {
  set.seed(3); n <- 120
  d <- data.frame(x = rnorm(n)); t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); ce <- runif(n, 0, 5)
  d$time <- pmin(t1, t2, ce); d$status <- ifelse(d$time == ce, 0, ifelse(t1 < t2, 1, 2)); p <- plogis(d$x)
  runs <- list(function(time, status, cause = 1) cindex(d$x, time, status, cause = cause),
               function(time, status, cause = 1) decision_curve(p, time, status, t = 2, cause = cause),
               function(time, status, cause = 1) brier_score(time, status, p, 2, cause = cause),
               function(time, status, cause = 1) auc_t(time, status, p, 2, cause = cause),
               function(time, status, cause = 1) calibration(time, status, p, 2, cause = cause))
  for (f in runs) {
    expect_error(f(replace(d$time, 1, -1), d$status), "time must be non-negative finite")
    expect_error(f(replace(d$time, 1, Inf), d$status), "time must be non-negative finite")
    expect_error(f(replace(d$time, 1, NA), d$status), "time must be non-negative finite")
    expect_error(f(as.character(d$time), d$status), "time must be non-negative finite")
    expect_error(f(d$time, d$status + 0.5), "status must be whole numbers")
    expect_error(f(d$time, as.character(d$status)), "status must be whole numbers")
    expect_error(f(d$time, factor(d$status)), "status must be whole numbers")
    expect_error(f(d$time, replace(d$status, 1, NA)), "status")
    expect_error(f(d$time, d$status, cause = 1.5), "cause must be a whole number")
  }
  expect_error(cindex(replace(d$x, 1:3, NA), d$time, d$status), "missing or infinite for 3 of 120")
  expect_error(cindex(replace(d$x, 1, Inf), d$time, d$status), "missing or infinite for 1 of 120")
  expect_error(cindex(numeric(0), numeric(0), integer(0)), "time must be")
  fit <- cox(Event(time, status == 1) ~ x, d)
  expect_error(cindex(fit, d$time, d$status), "time and status belong to a numeric score")
  # rows of newdata with missing values: weights given as a vector or as a column follow
  nd <- d; nd$x[1:5] <- NA; nd$w <- rep(1:2, length.out = n)
  whole <- cindex(fit, newdata = nd[-(1:5), ], weights = "w")
  expect_equal(cindex(fit, newdata = nd, weights = "w")$concordance, whole$concordance, tolerance = 1e-14)
  expect_equal(cindex(fit, newdata = nd, weights = nd$w)$se, whole$se, tolerance = 1e-14)
  # decision_curve(): names, thresholds, common subjects
  expect_error(decision_curve(list(a = p, a = rev(p)), d$time, d$status, t = 2), "names of risks must differ")
  expect_error(decision_curve(list("treat all" = p), d$time, d$status, t = 2), "default strategies")
  expect_error(decision_curve(p, d$time, d$status, t = 2, thresholds = "a"), "thresholds must be numbers")
  expect_equal(decision_curve(p, d$time, d$status, t = 2, thresholds = c(0.3, 0.1, 0.1))$table, decision_curve(p, d$time, d$status, t = 2, thresholds = c(0.1, 0.3))$table)
  g <- fg(Event(time, status) ~ x, d)
  expect_equal(as.data.frame(decision_curve(list(g = g, p = p), data = nd, t = 2)),
               as.data.frame(decision_curve(list(g = g, p = p[-(1:5)]), data = nd[-(1:5), ], t = 2)), tolerance = 1e-14)
  late <- transform(d, entry = time / 100)
  expect_error(decision_curve(cox(Event(time, status == 1, entry) ~ x, late), data = late, t = 2), "decision_curve\\(\\): the data have delayed entry")
  expect_error(risk_input(p, 2, label = 3), "label must be one non-empty string")
  expect_error(risk_input(p, 2, label = NA), "label must be one non-empty string")
  expect_error(assess_register("no_arguments", function() 1), "takes no argument")
  expect_error(assess_unregister(""), "one class name")
  # the generics of the two results
  ci <- cindex(d$x, d$time, d$status); dc <- decision_curve(p, d$time, d$status, t = 2)
  expect_equal(c(nobs(ci), nobs(dc)), c(n, n))
  expect_equal(as.data.frame(ci)$concordance, ci$concordance)
  expect_output(summary(ci), "Harrell"); expect_output(summary(dc), "net benefit")
  for (generic in list(coef, vcov, confint, logLik, residuals, predict, anova)) for (x in list(ci, dc)) expect_error(generic(x), "is not defined for an object of class")
  expect_error(plot(ci), "one number with its interval")
})

test_that("cindex() and decision_curve() evaluate a model on subjects who share a covariate value", {
  set.seed(8); n <- 160
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep(c("a", "b"), n / 2)), s = rep(1:2, each = n / 2))
  d$time <- rexp(n, 0.3 * exp(0.8 * d$x)); d$ev <- rbinom(n, 1, 0.7); d$left <- floor(d$time); d$right <- ifelse(d$ev == 1, d$left + 1, Inf)
  fit <- cox(Event(time, ev) ~ x + z + g + strata(s), d)
  one <- d[d$g == "a", ]; one$z <- 0
  lp <- as.double(predict(fit, newdata = one, type = "lp"))
  expect_equal(cindex(fit, newdata = one)$concordance, cindex(lp, one$time, one$ev)$concordance, tolerance = 1e-14)
  p <- 1 - as.double(predict(fit, newdata = one, times = 2, type = "survival"))
  expect_equal(decision_curve(fit, data = one, t = 2)$table, decision_curve(p, one$time, one$ev, t = 2)$table)
  gap <- d; gap$s[1:4] <- NA                                    # a missing stratum
  expect_equal(cindex(fit, newdata = gap)$n, n - 4L)
  expect_equal(decision_curve(fit, data = gap, t = 2)$n, n - 4L)
  ic <- parsurv(Interval(left, right) ~ x, d)
  expect_error(cindex(ic), "interval-censored"); expect_error(cindex(ic, newdata = d), "interval-censored")
  expect_error(decision_curve(ic, data = d, t = 2), "interval-censored")
  d$status <- d$ev
  b <- cifreg_binom(Event(time, status) ~ x, d, time = 2)
  expect_equal(cindex(b)$concordance, cindex(b, times = 2)$concordance)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  r <- risk_input(matrix(seq(0.01, 0.5, length.out = 60), 10), times = 1:6)
  expect_silent(plot(r))
  expect_true(all(is.na(cindex(d$x, d$time, d$ev, tau = 1e-9)$dfbeta)))        # no comparable pair
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_equal(length(unique(ggplot2::autoplot(r)$layers[[1L]]$data$panel)), 6L)
})
