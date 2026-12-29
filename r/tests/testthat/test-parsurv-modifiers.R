# parsurv() with weights, robust variance, cluster(), offset(), strata() and anc (shape covariates): identities that need no
# other package (replicated rows, shifted coefficients, closed-form means, residuals from predictions), survival::survreg, and
# the messages of refused combinations (project rule 13).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
skip_if_not_installed("survival")

pm_data <- function(n = 400, seed = 21) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4), v = rbinom(n, 1, 0.5), cl = sample(1:60, n, TRUE),
                  g = factor(sample(c("a", "b", "c"), n, TRUE)))
  t <- exp(1 + 0.4 * d$x1 - 0.5 * d$x2 + ifelse(d$v == 1, 0.6, 1.0) * rnorm(n)); cn <- runif(n, 0, 15)
  d$time <- pmin(t, cn); d$status <- as.integer(t <= cn); d$w <- 1 + (seq_len(n) %% 3); d$o <- 0.3 * d$x2 + 0.1
  d$entry <- runif(n, 0, 0.3) * d$time
  d
}

test_that("without modifiers parsurv() gives the estimates of the earlier engine, bit for bit", {
  d <- pm_data(); X <- as.matrix(d[, c("x1", "x2")])
  for (cs in list(c("weibull", "PH"), c("lognormal", "AFT"), c("gengamma", "AFT"), c("rp", "PH"), c("pwexp", "PH"))) {
    fit <- parsurv(Event(time, status, entry = entry) ~ x1 + x2, d, baseline = cs[1], scale = cs[2])
    old <- SurvX:::.par_fit(d$time, d$status, d$entry, X, cs[1], cs[2], NULL, 200L, 1e-10, fit@knots)
    expect_identical(fit@coefficients, old$theta)
    expect_identical(fit@vcov, old$var)
    expect_null(fit@weights); expect_null(fit@anc); expect_false(fit@robust)
  }
})

test_that("weights, offset() and cluster(): survival::survreg", {
  d <- pm_data()
  for (fam in c("weibull", "lognormal", "loglogistic", "exponential")) {
    sr <- survreg(Surv(time, status) ~ x1 + x2 + offset(o) + cluster(cl), d, weights = w, dist = fam, robust = TRUE)
    fit <- parsurv(Event(time, status) ~ x1 + x2 + offset(o) + cluster(cl), d, baseline = fam, scale = "AFT", weights = d$w)
    p <- length(coef(sr))
    expect_close(unname(coef(fit)[seq_len(p)]), unname(coef(sr)), 1e-8)
    if (fam != "exponential") expect_close(unname(coef(fit)[p + 1L]), log(sr$scale), 1e-8)
    expect_close(unname(vcov(fit)), unname(vcov(sr)), 1e-9)
    expect_close(unname(fit@vcov_model), unname(sr$naive.var), 1e-9)
    expect_close(as.numeric(logLik(fit)), sr$loglik[2], 1e-9)
    expect_true(fit@robust)
  }
  # robust = TRUE without cluster(): every subject its own cluster
  sr <- survreg(Surv(time, status) ~ x1 + x2, d, dist = "weibull", robust = TRUE)
  fit <- parsurv(Event(time, status) ~ x1 + x2, d, scale = "AFT", robust = TRUE)
  expect_close(unname(vcov(fit)), unname(vcov(sr)), 1e-9)
})

test_that("whole-number weights equal replicated rows; an offset shifts the coefficient of its covariate", {
  d <- pm_data(250)
  dd <- d[rep(seq_len(nrow(d)), d$w), ]
  for (b in c("weibull", "gompertz", "rp", "pwexp")) {
    an <- if (b == "pwexp") NULL else if (b == "rp") list(gamma1 = ~ v) else list(shape = ~ v)
    kn <- if (b == "rp") exp(1) else NULL; cu <- if (b == "pwexp") c(2, 5) else NULL
    a <- parsurv(Event(time, status) ~ x1 + x2 + strata(g), d, baseline = b, weights = d$w, anc = an, knots = kn, cuts = cu)
    r <- parsurv(Event(time, status) ~ x1 + x2 + strata(g), dd, baseline = b, anc = an, knots = kn, cuts = cu)
    expect_close(coef(a), coef(r), 1e-7)
    expect_close(as.numeric(logLik(a)), as.numeric(logLik(r)), 1e-8)
    expect_close(a@vcov_model, r@vcov_model, 1e-6)
  }
  # offset 0.3 * x2 + 0.1: the coefficient of x2 moves by -0.3 and the intercept by -0.1; the likelihood is the same
  for (b in c("weibull", "loglogistic", "gompertz")) {
    f0 <- parsurv(Event(time, status) ~ x1 + x2, d, baseline = b)
    f1 <- parsurv(Event(time, status) ~ x1 + x2 + offset(o), d, baseline = b)
    expect_close(unname(coef(f1) - coef(f0)), c(-0.1, 0, -0.3, rep(0, length(coef(f0)) - 3L)), 1e-6)
    expect_close(as.numeric(logLik(f1)), as.numeric(logLik(f0)), 1e-9)
    # predictions use the offset of newdata
    nd <- data.frame(x1 = c(0, 1), x2 = c(1, 0), o = c(0.4, 0.1))
    expect_close(predict(f1, nd, times = c(1, 4)), predict(f0, nd, times = c(1, 4)), 1e-6)
  }
})

test_that("strata() and anc: the model with stratum covariates on every parameter (flexsurv, if installed)", {
  skip_if_not_installed("flexsurv")
  d <- pm_data()
  ctl <- list(reltol = 1e-15, maxit = 10000)
  fit <- parsurv(Event(time, status) ~ x1 + x2 + strata(g), d, baseline = "lognormal", anc = list(scale = ~ v))
  fl <- flexsurv::flexsurvreg(Surv(time, status) ~ x1 + x2 + g, anc = list(sdlog = ~ v + g), data = d, dist = "lnorm", control = ctl)
  expect_gte(as.numeric(logLik(fit)), fl$loglik - 1e-8)
  expect_close(as.numeric(logLik(fit)), fl$loglik, 1e-6)
  cf <- coef(fl)
  expect_close(unname(coef(fit)), unname(cf[c("meanlog", "x1", "x2", "gb", "gc", "sdlog", "sdlog(v)", "sdlog(gb)", "sdlog(gc)")]), 1e-4)
  fw <- parsurv(Event(time, status) ~ x1 + x2, d, baseline = "weibull", anc = list(shape = ~ v), weights = d$w)
  fl <- flexsurv::flexsurvreg(Surv(time, status) ~ x1 + x2, anc = list(shape = ~ v), data = d, dist = "weibullPH", weights = w,
                              control = ctl)
  expect_close(as.numeric(logLik(fw)), fl$loglik, 1e-6)
})

test_that("predictions with strata, shape covariates and offset follow newdata; the mean has its closed form", {
  d <- pm_data()
  fit <- parsurv(Event(time, status) ~ x1 + offset(o) + strata(g), d, baseline = "weibull", scale = "AFT", anc = list(scale = ~ v))
  cf <- coef(fit)
  nd <- data.frame(x1 = c(0.5, -1), o = c(0.2, 0), g = c("c", "a"), v = c(1, 0))
  mu <- cf[["(Intercept)"]] + cf[["x1"]] * nd$x1 + nd$o + c(cf[["strata(g)=c"]], 0)
  lsig <- cf[["log(scale)"]] + cf[["log(scale):v"]] * nd$v + c(cf[["log(scale):strata(g)=c"]], 0)
  sig <- exp(lsig)
  expect_close(drop(predict(fit, nd, type = "mean")), exp(mu) * gamma(1 + sig), 1e-10)
  S <- predict(fit, nd, times = c(1, 3))
  expect_close(unname(S), exp(-exp(outer(1 / sig, log(c(1, 3))) - mu / sig)), 1e-10)
  # martingale residuals: status minus the cumulative hazard (with the entry term) at the own time of every subject
  r <- residuals(fit, "martingale")
  H <- vapply(seq_len(nrow(d)), function(i) predict(fit, d[i, ], times = d$time[i], type = "cumhaz")[1, 1], 0)
  expect_close(r, d$status - H, 1e-10)
  # the mean is infinite where it does not exist (Gompertz with a negative shape: a fraction never fails)
  set.seed(5); n <- 400; x1 <- rnorm(n); a0 <- -0.5; b0 <- 0.3 * exp(0.3 * x1)
  u <- runif(n); never <- u < exp(b0 / a0)
  tt <- rep(Inf, n); tt[!never] <- log(1 + a0 * (-log(u[!never])) / b0[!never]) / a0; cn <- runif(n, 2, 12)
  dg <- data.frame(x1 = x1, time = pmin(tt, cn), status = as.integer(tt <= cn))
  fgz <- parsurv(Event(time, status) ~ x1, dg, baseline = "gompertz")
  expect_lt(coef(fgz)[["shape"]], 0)
  expect_equal(unname(predict(fgz, data.frame(x1 = 0), type = "mean")[1, 1]), Inf)
})

test_that("messages of refused or incomplete input", {
  d <- pm_data(200)
  expect_error(parsurv(Event(time, status) ~ x1, d, baseline = "exponential", anc = list(shape = ~ v)),
               "anc: the exponential model has no shape parameter", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, anc = list(sigma = ~ v)),
               "anc: 'sigma' is not a shape parameter of the Weibull, proportional hazards (PH) model; its shape parameters are 'shape'",
               fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, anc = list(~ v)), "anc must be a named list of one-sided formulas", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, anc = list(shape = ~ strata(g))), "ordinary covariates only", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, weights = -d$w), "weights must be finite and non-negative", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, weights = d$w[-1]), "weights must have one value per row of data", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1, d, robust = NA), "robust must be TRUE or FALSE", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1 + strata(g), d, init = c(0, 0, 0)), "init must have 7 values", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1 + frailty(cl), d, robust = TRUE),
               "frailty() cannot be combined with robust = TRUE in parsurv()", fixed = TRUE)
  dn <- d; dn$v[3] <- NA
  expect_error(parsurv(Event(time, status) ~ x1, dn, anc = list(shape = ~ v)), "have missing or non-finite values", fixed = TRUE)
  fit <- parsurv(Event(time, status) ~ x1 + offset(o) + strata(g), d, anc = list(shape = ~ v))
  expect_error(predict(fit, data.frame(x1 = 0, o = 0, g = "a"), times = 1), "newdata does not have the variable(s) of anc", fixed = TRUE)
  expect_error(predict(fit, data.frame(x1 = 0, o = 0, v = 1), times = 1), "newdata does not have the strata variable(s): g", fixed = TRUE)
  expect_error(predict(fit, data.frame(x1 = 0, g = "a", v = 1), times = 1), "the model has an offset", fixed = TRUE)
  expect_error(predict(fit, data.frame(x1 = 0, o = 0, g = "z", v = 1), times = 1), "newdata has strata that are not in the data: z",
               fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1 + strata(x2), transform(d, x2 = x1 > 0, x1 = as.numeric(x1 > 0))),
               "a linear combination of the other covariates and strata (its effect cannot be separated from theirs): x1;", fixed = TRUE)
})

test_that("the modified model works with the other functions of the package", {
  d <- pm_data(300)
  fit <- parsurv(Event(time, status, entry = entry) ~ x1 + x2 + offset(o) + strata(g) + cluster(cl), d, baseline = "loglogistic",
                 anc = list(scale = ~ v), weights = d$w)
  out <- utils::capture.output(print(fit))
  expect_true(any(grepl("Model includes: case weights; offset; 3 strata (strata(g)); covariates of the shape parameter scale", out, fixed = TRUE)))
  expect_true(any(grepl("Standard errors: robust, clustered on 60 clusters (Lin & Wei 1989)", out, fixed = TRUE)))
  expect_true(any(grepl("likelihood ratio test not shown", out, fixed = TRUE)))
  expect_no_error(utils::capture.output(summary(fit)))
  e <- estimates(fit)
  expect_setequal(unique(e$role), c("baseline", "beta", "stratum", "shape", "anc"))
  expect_true(all(c("lin_wei1989", "jackson2016") %in% SurvX:::.method_keys(fit)))
  with_null_device({ hazard_plot(fit); plot(fit); hazard_plot(fit, newdata = d[1:2, ]); dist_plot(fit) })
  expect_no_error(adjusted_risk(fit, d, treatment = "x2", times = c(1, 3)))
  expect_error(cindex(fit, times = 3), "delayed entry")      # measures from time 0 are refused
  # interval-censored data with weights and strata: whole-number weights equal replicated rows
  d$L <- ifelse(d$status == 1, d$time * 0.8, d$time); d$R <- ifelse(d$status == 1, d$time * 1.2, Inf)
  a <- parsurv(Interval(L, R) ~ x1 + strata(g), d, weights = d$w)
  b <- parsurv(Interval(L, R) ~ x1 + strata(g), d[rep(seq_len(nrow(d)), d$w), ])
  expect_close(coef(a), coef(b), 1e-6)
  expect_close(predict(a, d[1:3, ], times = 2), predict(b, d[1:3, ], times = 2), 1e-6)
})
