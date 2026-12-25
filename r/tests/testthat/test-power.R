# sample_size_surv() and power_surv(): closed forms written here, the example of Lakatos (1988), errors and generics.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

test_that("Schoenfeld events and subjects equal the closed forms", {
  z <- qnorm(0.975) + qnorm(0.8)
  o <- sample_size_surv(0.8, hr = 0.7)
  expect_equal(o@result$events, z^2 / (0.25 * log(0.7)^2), tolerance = 1e-12)
  expect_true(is.na(o@result$n_total))
  # exponential hazard 0.2, no entry period, follow-up 3: P = 1 - exp(-lambda f) in each group
  o <- sample_size_surv(0.8, hr = 0.7, followup = 3, survival = 0.2, ratio = 2)
  p <- 2 / 3; P <- (1 - p) * (1 - exp(-0.6)) + p * (1 - exp(-0.6 * 0.7))
  expect_equal(o@result$events, z^2 / (p * (1 - p) * log(0.7)^2), tolerance = 1e-12)
  expect_equal(o@result$n_total, o@result$events / P, tolerance = 1e-12)
  expect_equal(o@result$n_experimental, o@result$n_total * p, tolerance = 1e-12)
  expect_equal(o@result$n_total_rounded, ceiling(o@result$n_total / 3) + ceiling(o@result$n_total * 2 / 3))
  # uniform entry over a: P = 1 - (exp(-l f) - exp(-l (f + a))) / (l a) (exact) and Simpson's rule
  o <- sample_size_surv(0.9, hr = 0.6, accrual = 2, followup = 1, survival = list(median = 3))
  l <- log(2) / 3; pe <- function(l) 1 - (exp(-l) - exp(-3 * l)) / (2 * l)
  expect_equal(o@result$prob_event, (pe(l) + pe(0.6 * l)) / 2, tolerance = 1e-12)
  s <- sample_size_surv(0.9, hr = 0.6, accrual = 2, followup = 1, survival = list(median = 3), integration = "simpson")
  S <- function(t, l) exp(-l * t); ps <- function(l) 1 - (S(1, l) + 4 * S(2, l) + S(3, l)) / 6
  expect_equal(s@result$prob_event, (ps(l) + ps(0.6 * l)) / 2, tolerance = 1e-12)
})

test_that("power_surv() inverts sample_size_surv()", {
  o <- sample_size_surv(c(0.8, 0.9), hr = 1.5, accrual = 1, followup = 2, survival = list(time = c(1, 2), surv = c(0.8, 0.7)))
  p <- power_surv(n = o@result$n_total, hr = 1.5, accrual = 1, followup = 2, survival = list(time = c(1, 2), surv = c(0.8, 0.7)))
  expect_equal(p@result$power, c(0.8, 0.9), tolerance = 1e-10)
  e <- power_surv(events = o@result$events, hr = 1.5)
  expect_equal(e@result$power, c(0.8, 0.9), tolerance = 1e-10)
  l <- sample_size_surv(0.85, hr = 0.6, method = "lakatos", accrual = 1, followup = 2, survival = 0.4, loss = 0.05, intervals = 40)
  pl <- power_surv(n = l@result$n_total, hr = 0.6, method = "lakatos", accrual = 1, followup = 2, survival = 0.4, loss = 0.05, intervals = 40)
  expect_equal(pl@result$power, 0.85, tolerance = 1e-8)
})

test_that("Freedman, cause-specific and subdistribution formulas", {
  z <- qnorm(0.975) + qnorm(0.8)
  o <- sample_size_surv(0.8, hr = 0.7, method = "freedman", prob_event = c(0.5, 0.4))
  expect_equal(o@result$events, z^2 * 1.7^2 / 0.3^2, tolerance = 1e-12)
  expect_equal(o@result$n_total, o@result$events / 0.45, tolerance = 1e-12)
  # Pintilie (2002) eq. (6): exponential cause-specific hazards, no entry period
  l1 <- 0.1; l2 <- 0.05; f <- 4
  p6 <- function(a, b) a / (a + b) * (1 - exp(-(a + b) * f))
  o <- sample_size_surv(0.8, hr = 0.6, type = "cause_specific", followup = f, survival = l1, competing = l2)
  expect_equal(o@result$n_total, z^2 / (0.25 * log(0.6)^2) / ((p6(l1, l2) + p6(0.6 * l1, l2)) / 2), tolerance = 1e-12)
  # Latouche et al. (2004) eq. (5) with F1 = 1 - (1 - F0)^hr
  o <- sample_size_surv(0.8, hr = 0.6, type = "subdistribution", followup = f, survival = l1, competing = l2, rho = 0.4)
  F0 <- p6(l1, l2)
  expect_equal(o@result$events, z^2 / (0.25 * log(0.6)^2 * (1 - 0.16)), tolerance = 1e-12)
  expect_equal(o@result$prob_event, (F0 + 1 - (1 - F0)^0.6) / 2, tolerance = 1e-12)
})

test_that("Lakatos (1988): the example of the paper", {
  h <- function(p) -log(1 - p)
  o <- sample_size_surv(0.9, hr = h(0.3935) / h(0.6321), method = "lakatos", followup = 2, survival = h(0.6321), loss = h(0.03),
                        noncompliance = h(0.04), dropin = h(0.05), intervals = 20)
  expect_equal(round(o@result$events), 102)
  expect_equal(round(o@result$n_total), 139)
  expect_equal(nrow(o@details), 20L)
  # non-proportional hazards and strata are accepted
  expect_no_error(sample_size_surv(0.8, hr = c(1, 0.6), hr_times = c(0, 1), method = "lakatos", followup = 3, survival = 0.3))
  st <- list(share = c(0.4, 0.6), survival = list(0.2, list(median = 2)))
  expect_no_error(sample_size_surv(0.8, hr = 0.7, method = "lakatos", followup = 3, strata = st))
})

test_that("inputs that have no meaning stop with a precise message", {
  expect_error(sample_size_surv(0.8, hr = 1), "must differ from 1")
  expect_error(sample_size_surv(1.2, hr = 0.7), "between 0 and 1")
  expect_error(sample_size_surv(0.8, hr = 0.7, method = "freedman", ratio = 2), "equal groups")
  expect_error(sample_size_surv(0.8, hr = 0.7, type = "cox", method = "lakatos"), "method = \"schoenfeld\" only")
  expect_error(sample_size_surv(0.8, hr = 0.7, rho = 0.3), "subdistribution")
  expect_error(sample_size_surv(0.8, hr = 0.7, noncompliance = 0.1, survival = 0.1, followup = 1), "lakatos")
  expect_error(sample_size_surv(0.8, hr = c(1, 0.7), hr_times = c(0, 1)), "lakatos")
  expect_error(sample_size_surv(0.8, hr = 0.7, survival = 0.1), "followup")
  expect_error(sample_size_surv(0.8, hr = 0.7, type = "cause_specific", survival = 0.1, followup = 2), "competing")
  expect_error(sample_size_surv(0.8, hr = 0.7, type = "subdistribution", survival = 0.1, competing = 0.1, followup = 2, loss = 0.1), "loss")
  expect_error(sample_size_surv(0.8, hr = 0.7, survival = list(median = -1), followup = 1), "median")
  expect_error(power_surv(n = 100, hr = 0.7), "probability of an event")
  expect_error(power_surv(n = 100, events = 50, hr = 0.7), "exactly one")
  expect_error(power_surv(events = 50, hr = 0.7, method = "lakatos", survival = 0.1, followup = 2), "give 'n'")
  expect_error(power_surv(n = 100, hr = 0.7, foo = 1), "unknown")
  expect_error(plot(sample_size_surv(0.8, hr = c(1, 0.6), hr_times = c(0, 1), method = "lakatos", followup = 3, survival = 0.3), what = "hr"),
               "constant hazard ratio")
})

test_that("SurvXPower answers the generics and sx_references()", {
  o <- sample_size_surv(c(0.8, 0.9), hr = 0.7, accrual = 2, followup = 3, survival = 0.2)
  expect_output(print(o), "Schoenfeld 1983")
  expect_output(print(summary(o)), "Rounded up")
  expect_s3_class(as.data.frame(o), "data.frame")
  expect_no_error(with_null_device(plot(o)))
  expect_no_error(with_null_device(plot(o, what = "hr")))
  expect_no_error(with_null_device(plot(o, what = "size_hr")))
  expect_no_error(with_null_device(plot(o, what = "size_power")))
  e <- power_surv(events = 200, hr = 0.7)
  expect_no_error(with_null_device(plot(e)))
  expect_no_error(with_null_device(plot(e, what = "size_power")))
  expect_error(plot(sample_size_surv(0.8, hr = 0.7, method = "freedman", followup = 3, survival = 0.2) |> (\(z) { z@settings$method <- "simulation"; z })(), what = "size_hr"),
               "closed-form methods")
  for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::AIC, stats::nobs, stats::residuals, stats::formula,
                 stats::model.matrix, stats::predict))
    expect_error(g(o), "is not defined for the result of sample_size_surv\\(\\), power_surv\\(\\) or roc_power\\(\\)")
  expect_error(report(o), "has no report")
  expect_output(print(sx_references(o)), "Schoenfeld DA \\(1983\\)")
  expect_output(print(sx_references("power_surv")), "Lakatos E \\(1988\\)")
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggplot2::autoplot(o), "ggplot")
  for (w in c("n", "hr", "size_hr", "size_power")) expect_s3_class(ggplot2::autoplot(o, what = w), "ggplot")
  # the size drawn at the design point is the size of the result
  for (w in c("n", "hr", "size_hr", "size_power")) {
    expect_no_error(with_null_device(plot(o, what = w, title = NULL, subtitle = "mine", xlab = "x", ylab = NULL)))
    g <- ggplot2::autoplot(o, what = w, title = "my title", subtitle = NULL, xlab = "my x")
    expect_equal(g$labels$title, "my title"); expect_null(g$labels$subtitle); expect_equal(g$labels$x, "my x")
    expect_null(ggplot2::autoplot(o, what = w, title = NULL)$labels$title)
  }
  sp <- SurvX:::.pw_plot_spec(o, "size_power")
  expect_equal(sp$point[2L], o@result$n_total[1L])
})

test_that("type = 'cox' with a covariate that is not two groups and with R^2 (Hsieh & Lavori 2000)", {
  z <- function(p) stats::qnorm(p)
  # eq. (2): D = (z_{1-a} + z_{1-b})^2 / (sigma^2 log^2 Delta); VIF 1 / (1 - R^2); n = D / P
  a <- sample_size_surv(0.8, hr = exp(1), type = "cox", sd_x = 0.3126, sides = 1, prob_event = 0.738)
  b <- sample_size_surv(0.8, hr = exp(1), type = "cox", sd_x = 0.3126, sides = 1, prob_event = 0.738, r2 = 0.1837)
  d1 <- (z(0.95) + z(0.8))^2 / 0.3126^2
  expect_equal(a@result$events, d1, tolerance = 1e-13)
  expect_equal(a@result$n_total, d1 / 0.738, tolerance = 1e-13)
  expect_equal(b@result$events, d1 / (1 - 0.1837), tolerance = 1e-13)
  expect_equal(ceiling(a@result$events), 64)                                   # the example of the paper: 64 deaths
  expect_true(all(is.na(b@result[c("n_control", "n_experimental", "n_control_rounded", "n_experimental_rounded")])))
  expect_equal(b@result$n_total_rounded, ceiling(b@result$n_total))
  # with the variance of a two-group indicator, eq. (2) is Schoenfeld's eq. (1); r2 with groups multiplies the events
  expect_equal(sample_size_surv(hr = 0.7, type = "cox", sd_x = 0.5, prob_event = 0.5)@result$events,
               sample_size_surv(hr = 0.7, type = "cox", prob_event = 0.5)@result$events, tolerance = 1e-14)
  expect_equal(sample_size_surv(hr = 0.7, type = "cox", prob_event = 0.5, r2 = 0.2)@result$events,
               sample_size_surv(hr = 0.7, type = "cox", prob_event = 0.5)@result$events / 0.8, tolerance = 1e-13)
  # power for n, and the probability of an event of the whole sample from 'survival'
  p <- power_surv(n = 100, hr = exp(1), type = "cox", sd_x = 0.3126, sides = 1, prob_event = 0.738, r2 = 0.1837)
  expect_equal(p@result$power, stats::pnorm(sqrt(100 * 0.738 * 0.3126^2 * (1 - 0.1837)) - z(0.95)), tolerance = 1e-13)
  s <- sample_size_surv(hr = 1.3, type = "cox", sd_x = 2, followup = 3, survival = 0.2)
  expect_equal(s@result$prob_event, 1 - exp(-0.6), tolerance = 1e-13)
  expect_output(print(s), "hazard ratio per unit of the covariate 1.3; standard deviation of the covariate 2")
  expect_output(print(b), "Hsieh & Lavori 2000")
  expect_output(print(sx_references(b)), "Hsieh FY, Lavori PW (2000)", fixed = TRUE)
  expect_no_error(with_null_device(plot(s)))
  expect_no_error(with_null_device(plot(s, what = "hr")))
  expect_s3_class(as.data.frame(s), "data.frame")
  # messages
  expect_error(sample_size_surv(hr = 1.3, sd_x = 2, prob_event = 0.5), "'sd_x' .* type = \"cox\"")
  expect_error(sample_size_surv(hr = 1.3, type = "cox", sd_x = 2, ratio = 2, prob_event = 0.5), "'ratio' has no meaning")
  expect_error(sample_size_surv(hr = 1.3, type = "cox", sd_x = 2, prob_event = c(0.5, 0.6)), "one probability")
  expect_error(sample_size_surv(hr = 1.3, r2 = 0.2, prob_event = 0.5), "'r2' .* type = \"cox\"")
  expect_error(sample_size_surv(hr = 1.3, type = "cox", r2 = 1, prob_event = 0.5), "'r2' must be >= 0 and < 1")
  expect_error(sample_size_surv(hr = 1.3, type = "cox", sd_x = 0, prob_event = 0.5), "'sd_x' must be a single finite number > 0")
  expect_error(sample_size_surv(hr = 1.3, type = "cox", sd_x = 2, method = "freedman", prob_event = 0.5), "schoenfeld")
})

test_that("method = \"simulation\" agrees with the closed forms within Monte Carlo error", {
  within <- function(sim, target, k = 4) expect_lt(abs(sim@result$power - target), k * sqrt(target * (1 - target) / sim@settings$nsim))
  # log-rank and Cox tests at the Schoenfeld sample size
  cf <- sample_size_surv(0.8, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
  for (tt in c("logrank", "cox_score", "cox_wald"))
    within(power_surv(n = cf@result$n_total_rounded, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4),
                      method = "simulation", test = tt, nsim = 400, seed = 11, rng = "core"), 0.8)
  # the mean number of events equals n times the exact probability of an event (piecewise hazard, entry, loss)
  s <- power_surv(n = 400, hr = 0.6, accrual = 1, followup = 2, survival = list(rate = c(0.2, 0.5), cut = c(0, 1)), loss = 0.1,
                  method = "simulation", nsim = 400, seed = 12, rng = "core")
  p <- power_surv(n = 400, hr = 0.6, accrual = 1, followup = 2, survival = list(rate = c(0.2, 0.5), cut = c(0, 1)), loss = 0.1)
  expect_lt(abs(s@result$events - 400 * p@result$prob_event), 4 * sqrt(400 * 0.5 / 400))
  expect_equal(s@result$closed_form, p@result$power, tolerance = 1e-14)
  # cause-specific hazard (Pintilie 2002) and subdistribution hazard (Latouche et al. 2004), both tests
  cs <- sample_size_surv(0.8, hr = 0.6, type = "cause_specific", followup = 4, survival = 0.15, competing = 0.1)
  within(power_surv(n = cs@result$n_total_rounded, hr = 0.6, type = "cause_specific", followup = 4, survival = 0.15, competing = 0.1,
                    method = "simulation", nsim = 400, seed = 13, rng = "core"), 0.8)
  sd <- sample_size_surv(0.8, hr = 0.6, type = "subdistribution", followup = 5, survival = 0.1, competing = 0.05)
  for (tt in c("fg_wald", "gray")) {
    o <- power_surv(n = sd@result$n_total_rounded, hr = 0.6, type = "subdistribution", followup = 5, survival = 0.1, competing = 0.05,
                    method = "simulation", test = tt, nsim = 400, seed = 14, rng = "core")
    within(o, 0.8)
    expect_lt(abs(o@result$events - sd@result$n_total_rounded * sd@result$prob_event), 4 * sqrt(sd@result$n_total_rounded * 0.3 / 400))
  }
  # the example of Lakatos (1988): loss, noncompliance and drop-in, 139 subjects for a power of 0.9
  within(power_surv(n = 139, hr = log(1 - 0.3935) / log(1 - 0.6321), method = "simulation", followup = 2, survival = -log(1 - 0.6321),
                    loss = -log(1 - 0.03), noncompliance = -log(1 - 0.04), dropin = -log(1 - 0.05), nsim = 400, seed = 15, rng = "core"), 0.9)
  # type I error under hr = 1 is not available (hr must differ from 1); a hazard ratio that changes sign of its effect over time
  o <- power_surv(n = 300, hr = c(0.5, 1.5), hr_times = c(0, 1), followup = 3, survival = 0.4, method = "simulation", nsim = 50, seed = 1,
                  rng = "core")
  expect_true(o@result$power >= 0 && o@result$power <= 1)
})

test_that("method = \"simulation\": strata, a covariate, adjustment, sample size, random numbers and messages", {
  st <- list(share = c(0.4, 0.6), survival = list(0.1, 0.3))
  o <- power_surv(n = 300, hr = 0.6, followup = 3, strata = st, method = "simulation", nsim = 200, seed = 2, rng = "core")
  l <- power_surv(n = 300, hr = 0.6, followup = 3, strata = st, method = "lakatos")
  expect_equal(o@result$closed_form, l@result$power, tolerance = 1e-14)
  expect_lt(abs(o@result$power - l@result$power), 4 * sqrt(0.25 / 200))
  # Hsieh & Lavori (2000): a normal covariate, with and without a correlated covariate in the model
  h <- sample_size_surv(0.8, hr = 1.3, type = "cox", sd_x = 1, followup = 3, survival = 0.3, r2 = 0.3)
  o <- power_surv(n = h@result$n_total_rounded, hr = 1.3, type = "cox", sd_x = 1, followup = 3, survival = 0.3, r2 = 0.3,
                  method = "simulation", test = "cox_score", nsim = 400, seed = 3, rng = "core")
  expect_lt(abs(o@result$power - 0.8), 4 * sqrt(0.16 / 400))
  expect_true(is.na(o@result$n_control) && is.na(o@result$n_experimental))
  # sample size: the smallest n whose simulated power reaches the target with the same trials
  s <- sample_size_surv(0.8, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 200, seed = 4, rng = "core")
  n <- s@result$n_total
  expect_gte(s@result$power, 0.8)
  expect_lt(power_surv(n = n - 1, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 200, seed = 4, rng = "core")@result$power, 0.8)
  expect_equal(s@result$n_total_rounded, n)
  # random numbers (ADR-008): the same seed gives the same result; rng = "core" leaves R's generator alone; seed = NULL follows set.seed()
  a <- power_surv(n = 100, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 50, seed = 9)
  b <- power_surv(n = 100, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 50, seed = 9)
  expect_identical(a@result, b@result)
  set.seed(1); r0 <- .Random.seed
  invisible(power_surv(n = 100, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 50, seed = 9, rng = "core"))
  expect_identical(.Random.seed, r0)
  set.seed(5); a <- power_surv(n = 100, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 50)
  set.seed(5); b <- power_surv(n = 100, hr = 0.6, followup = 2, survival = 0.3, method = "simulation", nsim = 50)
  expect_identical(a@result, b@result)
  # printing, generics, references
  expect_output(print(a), "simulation of 50 trials; analysis: log-rank test")
  expect_output(print(a), "Closed form for the same design \\(Schoenfeld 1983\\)")
  expect_output(print(s), "Rounded up")
  expect_output(print(sx_references(a)), "Beyersmann J, Latouche A")
  expect_s3_class(as.data.frame(s), "data.frame")
  expect_true(all(c("power_se", "events_q1", "events_median", "events_q3", "failed", "closed_form") %in% names(as.data.frame(a))))
  expect_no_error(with_null_device(plot(a)))
  expect_no_error(with_null_device(plot(a, what = "hr")))
  o <- power_surv(n = 300, hr = 0.6, type = "subdistribution", followup = 5, survival = 0.1, competing = 0.05, loss = 0.05,
                  method = "simulation", nsim = 20, seed = 1, rng = "core")
  expect_true(is.na(o@result$closed_form))
  expect_output(print(o), "No closed form applies")
  # messages
  b <- list(hr = 0.7, followup = 2, survival = 0.3, method = "simulation", nsim = 20, seed = 1)
  pw <- function(...) do.call(power_surv, utils::modifyList(c(list(n = 100), b), list(...)))
  expect_error(pw(test = "gray"), "does not apply to type = \"logrank\"")
  expect_error(pw(test = "nope"), "'test' must be one of")
  expect_error(power_surv(n = 100, hr = 0.7, followup = 2, survival = 0.3, test = "gray"), "with method = \"simulation\" only")
  expect_error(power_surv(events = 100, hr = 0.7, followup = 2, survival = 0.3, method = "simulation"), "'events' cannot be given")
  expect_error(power_surv(n = 100, hr = 0.7, method = "simulation"), "generates the trials from 'survival'")
  expect_error(pw(prob_event = 0.5, survival = NULL), "'prob_event' cannot be given")
  expect_error(pw(type = "cox", r2 = 0.2, test = "logrank"), "cannot adjust for the correlated covariate")
  expect_error(pw(type = "subdistribution", competing = 0.1, rho = 0.3, test = "gray"), "cannot adjust")
  expect_error(pw(type = "subdistribution", competing = 0.1, dropin = 0.1), "not available with type = \"subdistribution\"")
  expect_error(pw(type = "cox", sd_x = 1, noncompliance = 0.1), "not available with 'sd_x'")
  expect_error(pw(type = "cox", sd_x = 1, test = "logrank"), "does not apply")
  expect_error(pw(survival = NULL, strata = st, test = "cox_wald", type = "subdistribution", competing = 0.1), "does not apply")
  expect_error(pw(survival = NULL, strata = st, type = "subdistribution", competing = 0.1), "has no strata")
  expect_error(pw(nsim = 5), "'nsim' must be a whole number")
  expect_error(pw(rng = "core", seed = NULL), "needs a whole number as seed")
})

test_that("type = \"rmst\": Royston & Parmar (2013) design, closed forms, simulation test, messages", {
  # RMST and restricted SD of a piecewise exponential (Royston & Parmar 2013, eqs. 1-2, Appendix) against numerical integrals
  surv <- list(rate = c(0.264, 0.385, 0.425, 0.372), cut = 0:3)
  S <- function(t) exp(-vapply(t, function(u) sum(surv$rate * pmax(0, pmin(u, c(surv$cut[-1], Inf)) - surv$cut)), numeric(1)))
  a <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = 3.5, phi_size = 2000,
                        phi_reps = 5, seed = 1, rng = "core")
  r <- a@result
  I <- function(f) sum(vapply(1:4, function(j) integrate(f, c(0, 1, 2, 3)[j], c(1, 2, 3, 3.5)[j], rel.tol = 1e-11)$value, numeric(1)))
  mu0 <- I(S); sd0 <- sqrt(2 * I(function(t) t * S(t)) - mu0^2)
  S1 <- function(t) S(t)^0.7
  mu1 <- I(S1); sd1 <- sqrt(2 * I(function(t) t * S1(t)) - mu1^2)
  expect_equal(c(r$rmst_control, r$rmst_experimental, r$rsdst_control, r$rsdst_experimental), c(mu0, mu1, sd0, sd1), tolerance = 1e-9)
  # eq. (3) with sigma_j = phi_j RSDST_j (eq. 5)
  z <- qnorm(0.975) + qnorm(0.9)
  v <- (r$phi_control * sd0)^2 + (r$phi_experimental * sd1)^2
  expect_equal(r$n_total, 2 * z^2 * v / (mu1 - mu0)^2, tolerance = 1e-10)
  expect_equal(r$n_control_rounded, ceiling(r$n_total / 2))
  expect_true(r$phi_control >= 1 && r$phi_experimental >= 1)              # censoring before tau inflates the variance
  expect_true(is.finite(r$n_se) && is.na(r$power_se))
  # the power at the sample size returns the power (same draws: same phi)
  p <- power_surv(n = r$n_total, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = 3.5, phi_size = 2000,
                  phi_reps = 5, seed = 1, rng = "core")
  expect_equal(p@result$power, 0.9, tolerance = 1e-10)
  # unequal allocation (eq. 3 with r = 2) and one-sided test
  u <- sample_size_surv(0.8, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = 3.5, ratio = 2, sides = 1,
                        phi_size = 2000, phi_reps = 5, seed = 1, rng = "core")@result
  zu <- qnorm(0.95) + qnorm(0.8)
  expect_equal(u$n_total, 3 * zu^2 * ((u$phi_control * sd0)^2 + (u$phi_experimental * sd1)^2 / 2) / (mu1 - mu0)^2, tolerance = 1e-10)
  expect_equal(u$n_experimental, 2 * u$n_control, tolerance = 1e-12)
  # without censoring before tau (no accrual, follow-up beyond tau) phi is close to 1 (Royston & Parmar 2013, eq. 4)
  k <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, accrual = 0, followup = 3, tau = 3, phi_size = 5000,
                        phi_reps = 5, seed = 2, rng = "core", rmst_estimator = "km")@result
  expect_equal(c(k$phi_control, k$phi_experimental), c(1, 1), tolerance = 0.03)
  # tau = "optimal": the horizon with the smallest n on the grid; the grid is kept in details
  o <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = "optimal", phi_size = 2000,
                        phi_reps = 5, seed = 1, rng = "core")
  expect_equal(nrow(o@details), 51L)
  expect_equal(o@result$n_total, min(o@details$n_total))
  expect_equal(o@result$tau, o@details$tau[which.min(o@details$n_total)])
  expect_output(print(o), "chosen to minimise the number of subjects")
  g <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = c(2.5, 3, 4), phi_size = 2000,
                        phi_reps = 5, seed = 1, rng = "core")                  # several given horizons: the best of them
  expect_equal(g@details$tau, c(2.5, 3, 4))
  expect_equal(g@result$n_total, min(g@details$n_total))
  expect_output(print(g), "among 3 given values")
  po <- power_surv(n = 300, hr = 0.7, type = "rmst", survival = surv, accrual = 2, followup = 2, tau = "optimal", phi_size = 2000,
                   phi_reps = 5, seed = 1, rng = "core")
  expect_equal(po@result$power, max(po@details$power))
  # same seed, same result; rng = "R" leaves R's generator as it was
  set.seed(5); x1 <- runif(1)
  set.seed(5); b1 <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, followup = 4, tau = 3, phi_size = 500, phi_reps = 3,
                                      seed = 11)
  x2 <- runif(1)
  b2 <- sample_size_surv(0.9, hr = 0.7, type = "rmst", survival = surv, followup = 4, tau = 3, phi_size = 500, phi_reps = 3, seed = 11)
  expect_identical(b1@result, b2@result)
  expect_identical(x1, x2)                                                   # R's generator left as it was
  # printing, references, plots, summary
  expect_output(print(a), "Royston & Parmar 2013; variance inflation from 5 draws of 2000 subjects per group")
  expect_output(print(a), "Variance inflation by censoring \\(phi\\)")
  expect_output(print(sx_references(a)), "Royston P, Parmar MKB \\(2013\\)")
  expect_no_error(with_null_device(plot(a)))
  expect_s3_class(as.data.frame(a), "data.frame")
  expect_s7_class(summary(a), SurvX:::FitSummary)
  # simulation test of the RMST difference (eqs. 6-7), both estimators; closed form of the same design reported
  for (est in c("rp", "km")) {
    s <- power_surv(n = 200, hr = 0.6, type = "rmst", method = "simulation", survival = surv, accrual = 1, followup = 2, tau = 2.5,
                    nsim = 30, seed = 3, rng = "core", rmst_estimator = est, phi_size = 1000, phi_reps = 3)
    expect_true(s@result$power > 0.5 && is.finite(s@result$closed_form))
    expect_equal(s@result$tau, 2.5)
    expect_output(print(s), "difference of the restricted means at tau")
  }
  ss <- sample_size_surv(0.8, hr = 0.6, type = "rmst", method = "simulation", survival = surv, accrual = 1, followup = 2, tau = "optimal",
                         nsim = 30, seed = 3, rng = "core", phi_size = 1000, phi_reps = 3)
  expect_true(ss@result$tau >= 2 && ss@result$tau <= 3)
  # messages
  b <- list(hr = 0.7, survival = 0.3, followup = 3, tau = 2, type = "rmst", phi_size = 200, phi_reps = 2, seed = 1)
  sz <- function(...) do.call(sample_size_surv, utils::modifyList(b, list(...)))
  expect_error(sz(tau = NULL), "needs 'tau'")
  expect_error(sz(tau = 5), "must not exceed accrual \\+ followup")
  expect_error(sz(tau = "best"), "positive numbers or \"optimal\"")
  expect_error(sz(tau = c(1, -1)), "positive numbers or \"optimal\"")
  expect_error(sz(method = "schoenfeld"), "is computed by method = \"royston_parmar\"")
  expect_error(sample_size_surv(hr = 0.7, method = "royston_parmar", survival = 0.3, followup = 3), "is the method of type = \"rmst\"")
  expect_error(sample_size_surv(hr = 0.7, survival = 0.3, followup = 3, tau = 2), "used with type = \"rmst\" only")
  for (a1 in list(list(competing = 0.1), list(strata = list(share = 1, survival = list(0.3))), list(sd_x = 1), list(r2 = 0.2),
                  list(rho = 0.2), list(noncompliance = 0.1), list(dropin = 0.1)))
    expect_error(do.call(sz, a1), "not available with type = \"rmst\"")
  expect_error(sz(survival = NULL, prob_event = 0.5), "not available with type = \"rmst\"")
  expect_error(sz(survival = NULL), "needs the survival of the control group")
  expect_error(sz(test = "rmst"), "with method = \"simulation\" only")
  expect_error(sz(method = "simulation", test = "logrank"), "does not apply to type = \"rmst\"")
  expect_error(sample_size_surv(hr = 0.7, survival = 0.3, followup = 3, method = "simulation", test = "rmst", nsim = 20, seed = 1),
               "does not apply to type = \"logrank\"")
  expect_error(power_surv(events = 50, hr = 0.7, survival = 0.3, followup = 3, tau = 2, type = "rmst"), "'events' cannot be given")
  expect_error(sz(phi_reps = 1), "'phi_reps' must be a whole number")
  expect_error(sz(phi_size = 5), "'phi_size' must be a whole number")
  expect_error(sz(rng = "core", seed = NULL), "needs a whole number as seed")
  expect_error(sz(hr = c(1, 1), hr_times = c(0, 1)), "same restricted mean survival time")
})

test_that("simulated trials have the stated share of subjects in the experimental group", {
  # 3 of 8 subjects with ratio = 3 / 5, although 8 * (0.6 / 1.6) is below 3 in binary arithmetic
  s <- power_surv(n = 80, hr = 0.5, ratio = 0.6, followup = 2, survival = 0.4, method = "simulation", nsim = 50, seed = 1, rng = "core")@result
  expect_equal(c(s$n_control, s$n_experimental), c(50, 30))
})
