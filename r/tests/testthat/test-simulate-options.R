# Options of sim_surv() for the inputs of the package, trial layouts, simulate() of fitted models, hazards h(t, x) and simulation
# studies: generated data and truth against closed forms and independent computations, recovery by the fitted models, refusals.
ks_p <- function(t, cdf) suppressWarnings(stats::ks.test(t, cdf)$p.value)
one <- function(rate, ...) list(baseline = "exponential", rate = rate, ...)

test_that("covariates that change over follow-up: piecewise exponential distribution and recovery by cox()", {
  skip_on_cran()
  s <- sim_surv(n = 20000, causes = one(0.2, formula = ~ z, coef = 0.7), time_covariates = list(z = list(type = "binary", intercept = 0)),
                measure_times = c(0, 2, 4), tau = 8, seed = 1, rng = "core", truth_paths = 20000)
  d <- as.data.frame(s)
  expect_true(all(c("id", "start", "stop", "status", "z") %in% names(d)))
  expect_true(all(d$stop > d$start))
  # z is redrawn with probability 1/2 at every measurement time, so S(t) is a product of averages over the intervals
  seg <- function(len) 0.5 * (exp(-0.2 * len) + exp(-0.2 * exp(0.7) * len))
  S <- function(t) vapply(t, function(u) prod(vapply(c(0, 2, 4), function(a) if (u > a) seg((if (a < 4) min(u, a + 2) else u) - a) else 1, 0)), 0)
  last <- d[!duplicated(d$id, fromLast = TRUE), ]
  for (t in c(1, 3, 6)) expect_equal(mean(last$stop > t | (last$stop == t & last$status == 0)), S(t), tolerance = 0.012)
  expect_equal(unname(s@truth$survival[1, which.min(abs(s@truth$times - 4))]), S(s@truth$times[which.min(abs(s@truth$times - 4))]), tolerance = 0.005)
  f <- cox(Event(stop, status, start) ~ z, d)
  expect_equal(unname(coef(f)), 0.7, tolerance = 0.08)
})

test_that("offset, baseline by stratum, ancillary covariates and weights", {
  skip_on_cran()
  n <- 20000L
  d <- data.frame(z = rep(1, n))
  t1 <- as.data.frame(sim_surv(data = d, causes = one(0.2, offset = ~ z), seed = 2, rng = "core", truth = FALSE, tau = 1e6))$time
  expect_gt(ks_p(t1, function(t) stats::pexp(t, 0.2 * exp(1))), 1e-3)
  g <- data.frame(g = factor(rep(c("a", "b"), each = n / 2)))
  s <- sim_surv(data = g, causes = one(0.2, strata = ~ g, by = list(a = list(rate = 0.2), b = list(rate = 0.9))), seed = 3, rng = "core", tau = 1e6, times = c(1, 3))
  t2 <- as.data.frame(s)$time
  expect_gt(ks_p(t2[g$g == "a"], function(t) stats::pexp(t, 0.2)), 1e-3)
  expect_gt(ks_p(t2[g$g == "b"], function(t) stats::pexp(t, 0.9)), 1e-3)
  rows <- as.character(s@truth$at$g)
  expect_equal(unname(s@truth$survival[rows == "a", ]), exp(-0.2 * c(1, 3)), tolerance = 1e-8)
  expect_equal(unname(s@truth$survival[rows == "b", ]), exp(-0.9 * c(1, 3)), tolerance = 1e-8)
  # Weibull shape that depends on z: shape = exp(log(1.5) + 0.4 z)
  t3 <- as.data.frame(sim_surv(data = d, causes = list(baseline = "weibull", rate = 0.3, shape = 1.5, anc = list(shape = list(formula = ~ z, coef = 0.4))),
                               seed = 4, rng = "core", truth = FALSE, tau = 1e6))$time
  expect_gt(ks_p(t3, function(t) 1 - exp(-0.3 * t^(1.5 * exp(0.4)))), 1e-3)
  w <- as.data.frame(sim_surv(data = data.frame(z = 1:10), causes = one(1), weights = ~ z, seed = 1, rng = "core", truth = FALSE))
  expect_equal(w$weight, 1:10)
  expect_error(sim_surv(data = data.frame(z = -1:8), causes = one(1), weights = ~ z, seed = 1, rng = "core", truth = FALSE), "weight")
})

test_that("hazard h(t, x): exact for piecewise constant hazards, competing causes, refusals", {
  skip_on_cran()
  h <- function(t, x) ifelse(t <= 2, 0.1, 0.1 + 0.4 * x$z)
  n <- 4000L
  d <- data.frame(z = rep(0:1, n / 2))
  s <- sim_surv(data = d, causes = list(a = list(baseline = "user", hazard = h, grid = c(2, 40)), b = list(baseline = "user", hazard = function(t) 0.05 + 0 * t, grid = c(2, 40))),
                seed = 5, rng = "core", times = c(1, 5))
  x <- as.data.frame(s)
  F1 <- function(t, z) { h1 <- 0.1; h2 <- 0.1 + 0.4 * z; early <- h1 / (h1 + 0.05) * (1 - exp(-(h1 + 0.05) * pmin(t, 2)))
    early + ifelse(t > 2, exp(-(h1 + 0.05) * 2) * h2 / (h2 + 0.05) * (1 - exp(-(h2 + 0.05) * (t - 2))), 0) }
  r <- which(s@truth$at$z == 1)
  expect_equal(unname(s@truth$cif[r, , 1]), F1(c(1, 5), 1), tolerance = 1e-9)
  expect_equal(unname(s@truth$survival[r, 2]), exp(-0.15 * 2 - 0.55 * 3), tolerance = 1e-9)
  expect_equal(mean(x$time[x$z == 1] <= 5 & x$status[x$z == 1] == 1), F1(5, 1), tolerance = 0.04)
  expect_error(sim_surv(data = d, causes = list(baseline = "user", hazard = h, grid = c(2, 40)), cluster = c(10, 400), seed = 1), "hazard function")
  expect_error(sim_surv(causes = list(baseline = "user", hazard = h, grid = c(2, 40)), n = 10, seed = 1), "data")
  expect_match(paste(as.character(sim_describe(s)), collapse = " "), "Gauss-Legendre")
})

test_that("trial layout: analyses, data of a look, switching and refusals", {
  skip_on_cran()
  s <- sim_surv(n = 600, covariates = list(trt = sim_binary(0.5)), causes = one(0.1, formula = ~ trt, coef = -0.5),
                trial = sim_trial(accrual = 12, followup = 24, events = c(100, 200)), seed = 7, rng = "core")
  d <- as.data.frame(s)
  looks <- s@settings$trial$looks
  expect_equal(nrow(looks), 3L - 1L + as.integer(nrow(looks) == 3L))
  first <- sim_look(s, 1)
  expect_equal(sum(first$status), 100L)
  expect_true(all(first$accrual <= looks$calendar[1]))
  expect_true(all(first$time <= looks$calendar[1] - first$accrual + 1e-9))
  expect_true(all(d$accrual >= 0 & d$accrual <= 12))
  sw <- as.data.frame(sim_surv(n = 4000, covariates = list(trt = sim_binary(0.5)), causes = one(0.1, formula = ~ trt, coef = -1),
                               trial = sim_trial(accrual = 1, followup = 50, dropin = 0.2, treatment = "trt"), seed = 8, rng = "core"))
  # control arm: hazard 0.1 until an exponential(0.2) change, then 0.1 exp(-1)
  a <- 0.2; h0 <- 0.1; h1 <- 0.1 * exp(-1)
  S0 <- function(t) exp(-(h0 + a) * t) + a / (h0 + a - h1) * (exp(-h1 * t) - exp(-(h0 + a) * t))
  expect_equal(mean(sw$time[sw$trt == 0] > 8), S0(8), tolerance = 0.05)
  expect_error(sim_trial(accrual = 12), "followup")
  for (bad in list(NA, 0, 1.5, Inf, "", c(1, 2), list(), TRUE)) expect_error(sim_trial(1, 1, events = 5, count = bad), "'count' must be")
  for (bad in list(NA, 1, "", c("a", "b"), TRUE)) expect_error(sim_trial(1, 1, treatment = bad), "'treatment' must be")
  expect_error(sim_surv(n = 10, causes = one(1), tau = 3, trial = sim_trial(accrual = 1, followup = 1), seed = 1), "trial")
  expect_error(sim_look(sim_surv(n = 10, causes = one(1), seed = 1, truth = FALSE), 1), "sim_trial")
})

test_that("simulate() of fitted models follows the predicted curves", {
  skip_on_cran()
  base <- as.data.frame(sim_surv(n = 600, covariates = list(x = sim_normal()), causes = list(a = one(0.1, formula = ~ x, coef = 0.5), b = one(0.05)),
                                 censoring = cens_uniform(0, 30), seed = 9, rng = "core", truth = FALSE))
  base$ev <- as.integer(base$status == 1)
  nd <- data.frame(x = rep(0.5, 20000))
  p1 <- nd[1, , drop = FALSE]
  fits <- list(cox(Event(time, ev) ~ x, base), parsurv(Event(time, ev) ~ x, base))
  for (f in fits) {
    s <- simulate(f, newdata = nd, seed = 1, rng = "core")
    expect_equal(mean(s$time <= 8 & s$status == 1), 1 - as.numeric(predict(f, newdata = p1, times = 8, type = "survival")), tolerance = 0.03)
  }
  for (f in list(csc(Event(time, status) ~ x, base), csc(Event(time, status) ~ x, base, baseline = "weibull"), directcif(Event(time, status) ~ x, base))) {
    s <- simulate(f, newdata = nd, seed = 2, rng = "core")
    for (k in 1:2) expect_equal(mean(s$time <= 8 & s$status == k), as.numeric(predict(f, newdata = p1, times = 8, cause = k)), tolerance = 0.05)
  }
  two <- simulate(fits[[1]], nsim = 2, newdata = base["x"], censoring = cens_exponential(0.1), seed = 3, rng = "core")
  expect_length(two, 2L)
  expect_false(identical(two[[1]]$time, two[[2]]$time))
  expect_identical(simulate(fits[[1]], newdata = base["x"], seed = 4, rng = "core"), simulate(fits[[1]], newdata = base["x"], seed = 4, rng = "core"))
  expect_error(simulate(fits[[1]]), "newdata")
  expect_error(simulate(fg(Event(time, status) ~ x, base), newdata = nd), "not defined")
  expect_error(simulate(directcif(Event(time, status) ~ x, base, estimation = "weighted"), newdata = nd), "one cause only")
  expect_error(simulate(km(Event(time, ev) ~ 1, base), newdata = nd), "not defined")
})

test_that("sim_study(): measures against their formulas, targets, failures, resuming and figures", {
  skip_on_cran()
  sc <- expand_scenarios(n = c(100, 200), build = function(n) list(n = n, covariates = list(x = sim_normal()),
          causes = list(baseline = "weibull", rate = 0.1, shape = 1.2, formula = ~ x, coef = 0.5), censoring = cens_exponential(0.05)))
  expect_length(sc, 2L)
  m <- list(cox = list(fit = "cox", formula = Event(time, status) ~ x), bad = list(fit = "cox", formula = Event(time, status) ~ nothing))
  r <- sim_study(sc, m, nrep = 30, seed = 1, rng = "core")
  res <- as.data.frame(r); sm <- summary(r)
  i <- res$scenario == names(sc)[1] & res$method == "cox"
  e <- res$estimate[i]; se <- res$se[i]; z <- qnorm(0.975); k <- length(e)
  row <- sm[sm$scenario == names(sc)[1] & sm$method == "cox", ]
  expect_equal(row$truth, 0.5)
  expect_equal(row$bias, mean(e) - 0.5, tolerance = 1e-12)
  expect_equal(row$bias_mcse, sd(e) / sqrt(k), tolerance = 1e-12)
  expect_equal(row$empirical_se, sd(e), tolerance = 1e-12)
  expect_equal(row$empirical_se_mcse, sd(e) / sqrt(2 * (k - 1)), tolerance = 1e-12)
  expect_equal(row$mse, mean((e - 0.5)^2), tolerance = 1e-12)
  expect_equal(row$mse_mcse, sqrt(sum(((e - 0.5)^2 - mean((e - 0.5)^2))^2) / (k * (k - 1))), tolerance = 1e-12)
  expect_equal(row$mean_model_se, sqrt(mean(se^2)), tolerance = 1e-12)
  expect_equal(row$mean_model_se_mcse, sqrt(var(se^2) / (4 * k * mean(se^2))), tolerance = 1e-12)
  expect_equal(row$coverage, mean(e - z * se <= 0.5 & 0.5 <= e + z * se))
  expect_equal(row$be_coverage, mean(e - z * se <= mean(e) & mean(e) <= e + z * se))
  expect_equal(row$rejection, mean(2 * pnorm(-abs(e / se)) <= 0.05))
  expect_true(all(sm$failures[sm$method == "bad"] == 30))
  expect_match(attr(sm, "failures")$failure[1], "bad")
  expect_output(print(r), "Simulation study")
  expect_error(sim_study(sc, m, nrep = 2, seed = 1, on_error = "stop"), "replicate")
  # a longer study continues the shorter one, from a file and in parallel
  f <- tempfile()
  a <- sim_study(sc[1], m["cox"], nrep = 4, seed = 3, rng = "core", file = f)
  b <- sim_study(sc[1], m["cox"], nrep = 8, seed = 3, rng = "core", file = f, workers = 2)
  full <- sim_study(sc[1], m["cox"], nrep = 8, seed = 3, rng = "core")
  expect_identical(a@results$estimate, b@results$estimate[1:4])
  expect_identical(full@results$estimate, b@results$estimate)
  expect_error(sim_study(sc[2], m["cox"], nrep = 4, seed = 3, rng = "core", file = f), "another study")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (type in c("bias", "coverage", "rejection", "time")) expect_silent(plot(r, type))
  if (requireNamespace("ggplot2", quietly = TRUE)) for (type in c("bias", "coverage", "rejection", "time"))
    expect_s3_class(ggplot2::autoplot(r, type, title = NULL), "ggplot")
  expect_error(sim_study(list(a = list(n = 10, causes = one(1), seed = 2)), m, nrep = 1), "seed")
  expect_error(sim_study(sc, list(list(fit = "lm")), nrep = 1), "fit = one of")
})

test_that("sim_study(): every method with every target runs or leaves the target out", {
  skip_on_cran()
  sc <- list(two = list(n = 150, covariates = list(x = sim_binary(0.5)), causes = list(a = one(0.2, formula = ~ x, coef = 0.3), b = one(0.1)),
                        censoring = cens_exponential(0.05), times = c(1, 3)))
  f <- Event(time, status) ~ x
  m <- list(fg = list(fit = "fg", formula = f), csc = list(fit = "csc", formula = f), pcsc = list(fit = "csc", formula = f, baseline = "weibull"),
            dc = list(fit = "directcif", formula = f), gray = list(fit = "gray_test", group = "x"), binom = list(fit = "cifreg_binom", formula = f, time = 3),
            pseudo = list(fit = "pseudo_glm", formula = f, times = 3, type = "cuminc"))
  expect_warning(r <- sim_study(sc, m, nrep = 3, targets = c("coef", "cif", "survival", "rmst", "test", "loglik"), seed = 2, rng = "core"),
                 "no method gives the target \"survival\", \"rmst\"", fixed = TRUE)
  res <- as.data.frame(r)
  expect_equal(unique(res$error[!is.na(res$error)]), character(0))
  single <- list(one = list(n = 150, causes = one(0.2), censoring = cens_exponential(0.05), times = c(1, 3), tau = 6))
  m1 <- list(km = list(fit = "km", formula = Event(time, status) ~ 1), par = list(fit = "parsurv", formula = Event(time, status) ~ 1),
             tb = list(fit = "turnbull", formula = Event(time, status) ~ 1), rmst = list(fit = "rmst", tau = 6),
             user = function(d) list(estimate = c(m = mean(d$time))))
  r1 <- sim_study(single, m1[c("km", "par", "rmst", "user")], nrep = 3, targets = c("coef", "survival", "rmst"), seed = 2, rng = "core")
  expect_equal(unique(r1@results$error[!is.na(r1@results$error)]), character(0))
  km <- r1@summary[r1@summary$method == "km" & r1@summary$target == "survival", ]
  expect_true(all(is.finite(km$coverage)))
})

test_that("sim_describe() writes the added options", {
  s <- sim_surv(n = 50, covariates = list(z = sim_normal()), causes = list(baseline = "weibull", rate = 0.1, shape = 1.2, offset = ~ z,
                anc = list(shape = list(formula = ~ z, coef = 0.2))), weights = function(d) rep(1, nrow(d)), seed = 3, rng = "core")
  expect_s3_class(sim_describe(s), "SurvX::SurvXSimDescription")
  s <- sim_surv(n = 50, causes = one(0.2, formula = ~ z, coef = 0.5), time_covariates = list(z = list(type = "binary", intercept = 0)),
                measure_times = c(0, 2), tau = 5, seed = 1, rng = "core", truth_paths = 1000)
  expect_output(print(sim_describe(s)), "change over follow-up")
})

test_that("the truths and restricted means hold for extreme shapes", {
  skip_on_cran()
  s <- sim_surv(n = 2, causes = list(baseline = "weibull", rate = 0.001, shape = 1000), tau = 100, times = 100, seed = 1, rng = "core")
  expect_equal(as.numeric(s@truth$rmst)[1], 0.001^(-1 / 1000) * gamma(1 + 1 / 1000), tolerance = 1e-8)
  # one covariate interval, a very steep and a very flat cause: values from an integral on the log-time scale
  o <- .C(SurvX:::SX_sim_piece_truth, 1L, 2L, 0L, c(1L, 1L), c(0L, 0L), c(0L, 0L), c(0L, 0L), c(0L, 0L), 0, c(log(0.02), log(60), log(0.3), log(0.08)),
          0, 0, 6, dF = double(2), surv = double(1), rm = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  expect_equal(sum(o$dF) + o$surv, 1, tolerance = 1e-9)
  expect_equal(o$dF[1], 0.7398282601, tolerance = 1e-9)
  # a time-varying effect of size zero on a shape far below one gives the exponential-power closed form
  x <- sim_surv(n = 2, covariates = list(z = sim_binary(0.5)), causes = list(baseline = "weibull", rate = 8, shape = 0.05, tt = list(formula = ~ z, g = "linear", coef = 0)),
                truth_at = data.frame(z = 0), times = c(0.001, 6), tau = 6, seed = 1, rng = "core")
  expect_equal(as.numeric(x@truth$survival), exp(-8 * c(0.001, 6)^0.05), tolerance = 1e-10)
})

test_that("the restricted mean time lost is the area under a very steep incidence", {
  skip_on_cran()
  d <- as.data.frame(sim_surv(n = 400, covariates = list(x = sim_normal()), causes = list(list(baseline = "weibull", rate = 0.2, shape = 0.8),
                     list(baseline = "weibull", rate = 0.1, shape = 1.1)), censoring = cens_exponential(0.1), seed = 3, rng = "core"))
  f <- directcif(Event(time, status) ~ x, d, baseline = "weibull", estimation = "weighted")
  f@coefficients[] <- c(log(20), log(40), 0)
  nd <- data.frame(x = 0)
  cif <- function(v) as.numeric(predict(f, newdata = nd, times = exp(v))) * exp(v)
  ref <- integrate(cif, -Inf, log(5), rel.tol = 1e-12, subdivisions = 2000L)$value
  expect_equal(as.numeric(predict(f, newdata = nd, times = 5, type = "rmtl")), ref, tolerance = 1e-8)
})

test_that("covariate names of the outcome and text columns of truth_at", {
  one <- list(baseline = "exponential", rate = 0.1, formula = ~ g, coef = 0.5)
  expect_error(sim_surv(data = data.frame(time = 1:3), causes = list(baseline = "exponential", rate = 1)), "used for the outcome")
  expect_error(sim_surv(n = 5, covariates = list(status = sim_normal()), causes = list(baseline = "exponential", rate = 1)), "used for the outcome")
  d <- data.frame(g = rep(c("a", "b"), 20))
  s <- sim_surv(data = d, causes = one, tau = 10, times = c(2, 5), truth_at = data.frame(g = "b"), seed = 1, rng = "core")
  expect_equal(as.numeric(s@truth$survival), exp(-0.1 * exp(0.5) * c(2, 5)), tolerance = 1e-12)
  expect_error(sim_surv(data = d, causes = one, tau = 10, truth_at = data.frame(g = "c")), "do not occur in the data")
  h <- sim_surv(n = 5, covariates = list(x = sim_normal()), causes = list(baseline = "user", hazard = function(t, x) 0.1 + 0 * t, grid = c(1, 20)), seed = 1, rng = "core")
  expect_identical(names(h@data), c("time", "status", "x"))
})

test_that("sim_study() and sim_surv() refuse impossible times, truth rows and correlations", {
  k <- list(k = list(fit = "km", formula = Event(time, status) ~ 1)); sc <- list(list(n = 20, causes = list(baseline = "exponential", rate = 1)))
  expect_error(sim_study(sc, k, nrep = 1, times = Inf), "increasing non-negative")
  expect_error(sim_study(sc, k, nrep = 1, truth_at = data.frame()), "truth_at must be")
  expect_error(sim_surv(n = 5, covariates = list(x = sim_normal()), cor = 2, causes = list(baseline = "exponential", rate = 1)), "above -1 and below 1")
})
