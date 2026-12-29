# sim_describe() and report() of simulated data: every option of sim_surv() is described, with the values used.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

sd_text <- function(x, ...) paste(as.character(sim_describe(x, ...)), collapse = " ")
sd_flat <- function(x) gsub("\\s+", " ", sd_text(x))
w <- function(..., formula = NULL, coef = NULL) c(list(baseline = "weibull", rate = 0.15, shape = 1.2), list(...), if (!is.null(formula)) list(formula = formula, coef = coef))
sim <- function(..., n = 60, seed = 7) sim_surv(n = n, ..., seed = seed, rng = "core")

test_that("every argument of sim_surv() is stored with the data", {
  d <- sim(causes = w())
  expect_setequal(setdiff(names(d@settings$spec), c("rng_kind", "versions")), names(formals(sim_surv)))
})

test_that("every option of sim_surv() can be described", {
  x <- list(x = sim_normal(), z = sim_binary(0.4))
  spline <- list(scale = "cif", baseline = "spline", knots = log(c(0.5, 2, 8)), theta = c(-2, 1, 0.01), formula = ~ x, coef = 0.3)
  cases <- list(
    plain = sim(causes = w()),
    causes = sim(causes = list(relapse = w(formula = ~ x + z, coef = c(0.5, -0.25)), death = list(baseline = "gompertz", rate = 0.05, shape = 0.1)), covariates = x, cor = 0.3),
    families = sim(causes = list(w(), list(baseline = "lognormal", location = 1, shape = 0.8), list(baseline = "loglogistic", location = 1, shape = 0.7),
                                 list(baseline = "gengamma", location = 1, shape = 0.9, Q = 0.5), list(baseline = "pwexp", cuts = c(1, 2), rates = c(0.1, 0.2, 0.1)),
                                 list(baseline = "rp", knots = log(c(0.5, 2, 8)), theta = c(-3, 1, 0.01)), list(baseline = "exponential", scale = "AFT", location = 2),
                                 list(baseline = "weibull", scale = "AFT", location = 2, shape = 1.5))),
    tt = sim(causes = w(formula = ~ x, coef = 0.5, tt = list(list(formula = ~ x, g = "log", coef = -0.1), list(formula = ~ z, g = "step", coef = 0.4, cuts = 2))), covariates = x),
    sd = sim(causes = list(list(scale = "subdistribution", plateau = 0.4, baseline = "exponential", rate = 1, formula = ~ x, coef = 0.5), list(baseline = "exponential", rate = 0.3)), covariates = x),
    sdtt = sim(causes = list(list(scale = "subdistribution", plateau = 0.4, baseline = "exponential", rate = 1, tt = list(formula = ~ x, g = "linear", coef = -0.1)), list(baseline = "exponential", rate = 0.3)), covariates = x),
    cif = sim(causes = list(list(scale = "cif", baseline = "mix_weibull", p = 0.4, lambda = 0.3, kappa = 1.2, formula = ~ x, coef = 0.3),
                            list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.2, link = "PO", formula = ~ x, coef = -0.2)), covariates = x, tau = 8),
    constrained = sim(causes = list(list(scale = "cif", baseline = "logistic3", b = 1, c = 2, p = 0.4), list(scale = "cif_conditional", cond = "weibull", lambda = 0.3, kappa = 1.1, timing_formula = ~ x, timing_coef = 0.2)), covariates = x, tau = 8),
    tvc = sim(causes = c(spline, list(tvc = list(formula = ~ z, coef = c(0.1, 0)))), covariates = x, tau = 8),
    mech = sim(causes = w(), censoring = list(cens_administrative(9), cens_exponential(0.05), cens_uniform(0, 12), cens_weibull(1.5, 10), cens_dependent(~ x, 0.4, rate = 0.05), function(n) rep(20, n)), covariates = x),
    model = sim(causes = w(), censoring = list(baseline = "exponential", rate = 0.1), tau = 10),
    groups = sim(causes = w(), censoring = list("0" = cens_exponential(0.1), "1" = list(baseline = "exponential", rate = 0.2)), censoring_strata = ~ z, covariates = x),
    entry = sim(causes = w(), entry = cens_uniform(0, 1), covariates = x, truth_at = data.frame(x = 0, z = 0)),
    frailty = sim(causes = list(w(), w()), cluster = c(15, 4), frailty = list(variance = 0.5, shared_across_causes = FALSE, cor = 0.4), n = 60),
    informative = sim(causes = w(), frailty = list(dist = "lognormal", variance = 0.5), censoring = cens_informative(0.05)),
    cure = sim(causes = w(), cure = list(type = "nonmixture", fraction = 0.3, formula = ~ x, coef = 0.5), covariates = x, tau = 10),
    target = sim(causes = list(a = w(), b = w()), target = list(censored = 0.3, events = c(2, 1))),
    ties = sim(causes = w(), round = list(step = 0.5), truth = FALSE),
    data = sim(causes = w(formula = ~ g, coef = c(0.2, 0.4)), data = data.frame(g = factor(rep(c("a", "b", "c"), 20))), n = NULL),
    fixed = sim(causes = w(formula = ~ x, coef = 0.1), covariates = list(x = sim_fixed(seq_len(60) / 60), g = sim_categorical(c("a", "b")), u = sim_uniform(0, 1), f = function(n) rep(1, n)), truth_at = data.frame(x = 0.5)))
  for (nm in names(cases)) for (fm in c("text", "markdown", "latex")) {
    out <- sim_describe(cases[[nm]], fm)
    lines <- as.character(out)
    expect_true(length(lines) > 20L && !anyNA(lines), label = paste(nm, fm))
    expect_true(nrow(as.data.frame(out)) >= 1L, label = paste(nm, "parameters"))
  }
  expect_match(sd_flat(cases$plain), "seed = 7")
  expect_match(sd_flat(cases$causes), "x: 0.5, z: -0.25")
  expect_match(sd_flat(cases$causes), "Gaussian copula")
  expect_match(sd_flat(cases$tt), "g\\(t\\) = log t")
  expect_match(sd_flat(cases$sd), "Fine and Gray")
  expect_match(sd_flat(cases$mech), "function supplied by the user")
  expect_match(sd_flat(cases$mech), paste("Stream seed", SurvX:::.seed_plus(7L, 102L)))
  expect_match(sd_flat(cases$groups), paste("Stream seed", SurvX:::.seed_plus(SurvX:::.seed_plus(7L, 8000L), 101L)))
  expect_match(sd_flat(cases$entry), "were discarded")
  expect_match(sd_flat(cases$informative), "informative")
  expect_match(sd_flat(cases$cure), "non-mixture|nonmixture")
  tg <- cases$target
  expect_match(sd_flat(tg), sprintf("%.15g", tg@settings$target$multipliers[[2L]]), fixed = TRUE)
  expect_match(sd_text(cases$cif, "latex"), "\\\\subsection\\*\\{4. Algorithm\\}")
})

test_that("with 'theta' the coefficients are those of 'theta', and 'coef' is refused", {
  sp <- list(baseline = "rp", knots = log(c(0.5, 2, 8)), theta = c(-1.5, 0.3, 1.1, 0.02), formula = ~ x)
  x <- list(x = sim_normal())
  d <- sim(causes = sp, covariates = x)
  par <- as.data.frame(sim_describe(d))
  expect_identical(par$value[par$parameter == "coefficients"], "x: 0.3")
  expect_error(sim(causes = c(sp, list(coef = 2)), covariates = x), "leave 'coef' out")
})

test_that("what a re-implementation needs is stated", {
  x <- list(x = sim_normal(), z = sim_binary(0.4))
  d <- sim(causes = w(tt = list(formula = ~ x + z, g = "step", coef = matrix(c(0.4, -0.3, -0.6, 0.5), 2), cuts = c(1, 3))), covariates = x)
  par <- as.data.frame(sim_describe(d))
  expect_identical(par$value[par$parameter == "time-varying effect, g = step, interval (1, 3]"], "x: 0.4, z: -0.3")
  expect_identical(par$value[par$parameter == "time-varying effect, g = step, interval (3, Inf]"], "x: -0.6, z: 0.5")
  s <- sim(causes = list(scale = "cif", baseline = "spline", knots = c(-1, 0, 2), theta = c(-2, 1, 0.01), formula = ~ x, coef = 0.3,
                         tvc = list(formula = ~ z, coef = c(0.1, 0))), covariates = x, tau = 8)
  par <- as.data.frame(sim_describe(s))
  expect_identical(par$value[par$parameter == "spline coefficients gamma"], "-2, 1, 0.01")
  expect_identical(par$value[par$parameter == "time-varying effects on spline coefficient 1"], "z: 0.1")
  txt <- sd_flat(s)
  expect_match(txt, "(log t - k_min) / (k_max - k_min)", fixed = TRUE)
  expect_match(txt, "0xBF58476D1CE4E5B9", fixed = TRUE)
  expect_match(txt, "distribution function (not its survival function)", fixed = TRUE)
  g <- sim(causes = w(), covariates = x, censoring = list("0" = cens_exponential(0.1), "1" = cens_exponential(0.2)), censoring_strata = ~ z)
  expect_match(sd_flat(g), "i-th subject of the group")
  expect_match(sd_flat(sim(causes = w(), entry = cens_uniform(0, 1))), "blocks b = 1, 2, 3")
})

test_that("report() writes the description of simulated data", {
  d <- sim(causes = w(formula = ~ x, coef = 0.5), covariates = list(x = sim_normal()))
  f <- tempfile(fileext = ".html"); on.exit(unlink(f))
  expect_identical(report(d, f), f)
  html <- paste(readLines(f), collapse = " ")
  expect_match(html, "Data-generating mechanism")
  expect_match(html, "Morris")
  expect_match(html, "x: 0.5")
})

test_that("sim_describe() refuses other objects and the generics say what to use", {
  expect_error(sim_describe(1), "takes the result of sim_surv")
  d <- sim(causes = w())
  old <- d; old@settings$spec <- NULL
  expect_error(sim_describe(old), "does not store")
  bad <- d; bad@settings$spec$extra <- 1
  expect_error(sim_describe(bad), "nothing is left out silently")
  x <- sim_describe(d)
  expect_output(print(x), "Algorithm")
  expect_output(summary(x), "parameter")
  expect_error(plot(x), "is not defined")
  expect_error(coef(x), "sim_describe")
  expect_error(predict(x), "sim_describe")
})

test_that("a parametric censoring list is not ignored with cure or censoring groups", {
  a <- sim(causes = w(), cure = list(fraction = 0.3), censoring = list(baseline = "exponential", rate = 0.5), tau = 10, n = 500)
  b <- sim(causes = w(), cure = list(fraction = 0.3), tau = 10, n = 500)
  expect_true(sum(a@data$status == 0L) > sum(b@data$status == 0L))
  g <- sim(causes = w(), covariates = list(z = sim_binary(0.5)), censoring = list("0" = NULL, "1" = list(baseline = "exponential", rate = 1)), censoring_strata = ~ z, n = 500)
  expect_true(any(g@data$status[g@data$z == 1] == 0L))
  expect_true(all(g@data$status[g@data$z == 0] == 1L))
})

test_that("interval censoring is described with its schedule and stream", {
  d <- sim(causes = w(), censoring = cens_exponential(0.1), tau = 5, interval = list(visits = c(1, 2, 4), miss = 0.25, jitter = 0.1))
  txt <- sd_flat(d)
  expect_match(txt, "limits left and right")
  expect_match(txt, "min(C, tau = 5)", fixed = TRUE)
  expect_match(txt, paste("stream with seed", SurvX:::.seed_plus(7L, 3L)), fixed = TRUE)
  p <- as.data.frame(sim_describe(d))
  expect_identical(p$value[p$component == "examinations"], c("1, 2, 4", "0.25", "0.1"))
})

test_that("discrete time, logistic assignment and separable truth are described", {
  d <- sim(causes = list(y = list(scale = "discrete", breaks = 0:3, intercept = -1.5, formula = ~ a, coef = -0.6),
                         d = list(scale = "discrete", intercept = -2, formula = ~ a, coef = 0.5)),
           covariates = list(x = sim_normal(), a = sim_binary(0.5, ~ x, 0.7)), separable = list(treatment = "a"))
  txt <- sd_flat(d)
  expect_match(txt, "Time is discrete", fixed = TRUE)
  expect_match(txt, "assigned by a logistic model", fixed = TRUE)
  expect_match(txt, paste("from its own stream with seed", SurvX:::.seed_plus(7L, 402L)), fixed = TRUE)
  expect_match(txt, "Separable effects|separable effects")
  p <- as.data.frame(sim_describe(d))
  expect_identical(p$value[p$parameter == "end points of the intervals (breaks)"], "0, 1, 2, 3")
  f <- sim(causes = list(w(formula = ~ a, coef = 0.3), w()), covariates = list(a = sim_binary(0.5)), separable = list(treatment = "a"),
           frailty = list(variance = 0.5))
  expect_match(sd_flat(f), "not identified")
})

test_that("time-varying covariates and discrete censoring are described with their streams", {
  d <- sim(causes = list(list(scale = "discrete", breaks = 0:3, intercept = -2, formula = ~ h, coef = 0.4), list(scale = "discrete", intercept = -2)),
           time_covariates = list(h = list(type = "binary", intercept = -1, formula = ~ h_lag, coef = 1)),
           censoring = list(scale = "discrete", intercept = -3), truth_paths = 2000)
  txt <- sd_flat(d)
  expect_match(txt, "change over follow-up")
  expect_match(txt, "k = 20001 + 100 j + c", fixed = TRUE)
  expect_match(txt, "Censoring of interval j", fixed = TRUE)
  expect_match(txt, "Monte Carlo")
  p <- as.data.frame(sim_describe(d))
  expect_identical(p$value[p$component == "time covariate" & p$parameter == "type"], "binary")
})

test_that("offset, shape covariates, strata, weights, trial, switching, h(t, x) and continuous time covariates are described", {
  x <- list(x = sim_normal(), z = sim_binary(0.4))
  arm <- list(arm = sim_binary(0.5))
  trial <- sim(causes = w(formula = ~ arm, coef = -0.4), covariates = arm, trial = sim_trial(accrual = 6, followup = 6, events = c(20, 40)))
  cases <- list(
    offset = sim(causes = w(formula = ~ x, coef = 0.4, offset = ~ 0.3 * z), covariates = x),
    anc = sim(causes = w(anc = list(shape = list(formula = ~ z, coef = 0.3))), covariates = x),
    strata = sim(causes = list(baseline = "weibull", strata = ~ z, by = list("0" = list(rate = 0.1, shape = 1.2), "1" = list(rate = 0.3, shape = 0.8))), covariates = x),
    weights = sim(causes = w(), covariates = x, weights = ~ 1 + z),
    trial = trial,
    piecewise = sim(causes = w(), trial = sim_trial(accrual = list(cut = c(0, 2, 6), rate = c(1, 3)), followup = 4, calendar = c(5, 9))),
    switching = sim(causes = w(formula = ~ arm, coef = -0.6), covariates = arm, truth_at = data.frame(arm = c(0, 1)),
                    trial = sim_trial(accrual = 4, followup = 8, noncompliance = 0.1, dropin = 0.2, treatment = "arm")),
    hazard = sim(causes = list(baseline = "user", hazard = function(t, x) 0.1 * exp(0.5 * x$x) + 0 * t, grid = c(1, 20)), covariates = x),
    continuous = sim(causes = w(formula = ~ h, coef = 0.5), time_covariates = list(h = list(type = "binary", intercept = -1, formula = ~ h_lag, coef = 1)),
                     measure_times = c(0, 1, 2.5), tau = 6, truth_paths = 1000))
  for (nm in names(cases)) for (fm in c("text", "markdown", "latex")) {
    out <- sim_describe(cases[[nm]], fm)
    expect_true(length(as.character(out)) > 20L && !anyNA(as.character(out)), label = paste(nm, fm))
  }
  expect_match(sd_flat(cases$offset), "eta(x) = beta'x + o(x)", fixed = TRUE)
  par <- function(nm) as.data.frame(sim_describe(cases[[nm]]))
  expect_identical(par("trial")$value[par("trial")$parameter == "events of the analyses"], "20, 40")
  expect_identical(par("piecewise")$value[par("piecewise")$parameter == "relative rates"], "1, 3")
  expect_identical(par("switching")$value[par("switching")$parameter == "drop-in rate (other arm)"], "0.2")
  expect_identical(par("hazard")$value[par("hazard")$parameter == "grid"], "1, 20")
  expect_match(sd_flat(cases$hazard), "0.1 * exp(0.5 * x$x) + 0 * t", fixed = TRUE)
  expect_identical(par("continuous")$value[par("continuous")$parameter == "measurement times"], "0, 1, 2.5")
})
