# sim_surv(): generated times against the exact distribution of every baseline, the cumulative incidence of competing causes against the
# truth, the truth against closed forms, reproducibility and messages (stage SIM1)
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
ks_p <- function(t, cdf) suppressWarnings(stats::ks.test(t, cdf)$p.value)

test_that("every baseline reproduces its exact distribution (Kolmogorov-Smirnov, PH and AFT)", {
  skip_on_cran()
  n <- 20000L
  gen <- function(sp, seed) { s <- sim_surv(n = n, causes = sp, seed = seed, rng = "core", truth = FALSE, tau = 1e6); as.data.frame(s)$time }
  # exponential PH
  expect_gt(ks_p(gen(list(baseline = "exponential", rate = 0.7), 1), function(t) stats::pexp(t, 0.7)), 1e-3)
  # Weibull PH: H = rate t^shape
  expect_gt(ks_p(gen(list(baseline = "weibull", rate = 0.4, shape = 1.7), 2), function(t) 1 - exp(-0.4 * t^1.7)), 1e-3)
  # Weibull AFT: log T = location + sigma W, shape = 1 / sigma
  expect_gt(ks_p(gen(list(baseline = "weibull", scale = "AFT", location = 0.5, shape = 2), 3), function(t) stats::pweibull(t, shape = 2, scale = exp(0.5))), 1e-3)
  # Gompertz: H = rate (exp(a t) - 1) / a
  expect_gt(ks_p(gen(list(baseline = "gompertz", rate = 0.3, shape = 0.4), 4), function(t) 1 - exp(-0.3 * (exp(0.4 * t) - 1) / 0.4)), 1e-3)
  # log-normal and log-logistic AFT
  expect_gt(ks_p(gen(list(baseline = "lognormal", location = 0.2, shape = 0.8), 5), function(t) stats::plnorm(t, 0.2, 0.8)), 1e-3)
  expect_gt(ks_p(gen(list(baseline = "loglogistic", location = 0.2, shape = 0.6), 6), function(t) stats::plogis((log(t) - 0.2) / 0.6)), 1e-3)
  # piecewise exponential: rate 1 on (0, 1], 3 afterwards
  expect_gt(ks_p(gen(list(baseline = "pwexp", cuts = 1, rates = c(1, 3)), 7), function(t) ifelse(t <= 1, 1 - exp(-t), 1 - exp(-1 - 3 * (t - 1)))), 1e-3)
  # Royston-Parmar with two knots: log H = g0 + g1 log t, a Weibull PH with rate exp(g0) and shape g1
  expect_gt(ks_p(gen(list(baseline = "rp", theta = c(-0.5, 1.4), knots = c(-1, 2)), 8), function(t) 1 - exp(-exp(-0.5) * t^1.4)), 1e-3)
  # covariates: PH Weibull with x = 1, rate multiplied by exp(coef)
  d <- data.frame(x = rep(1, n))
  t1 <- as.data.frame(sim_surv(data = d, causes = list(baseline = "weibull", rate = 0.4, shape = 1.7, formula = ~ x, coef = 0.6), seed = 9, rng = "core", truth = FALSE, tau = 1e6))$time
  expect_gt(ks_p(t1, function(t) 1 - exp(-0.4 * exp(0.6) * t^1.7)), 1e-3)
  # AFT covariate: log T shifts by coef
  t2 <- as.data.frame(sim_surv(data = d, causes = list(baseline = "lognormal", location = 0.2, shape = 0.8, formula = ~ x, coef = -0.5), seed = 10, rng = "core", truth = FALSE, tau = 1e6))$time
  expect_gt(ks_p(t2, function(t) stats::plnorm(t, 0.2 - 0.5, 0.8)), 1e-3)
  skip_if_not_installed("flexsurv")
  tg <- gen(list(baseline = "gengamma", location = 0.3, shape = 0.9, Q = 0.7), 11)
  expect_gt(ks_p(tg, function(t) flexsurv::pgengamma(t, mu = 0.3, sigma = 0.9, Q = 0.7)), 1e-3)
})

test_that("cumulative incidence of competing causes and the survival of the data agree with the truth", {
  skip_on_cran()
  n <- 60000L
  d <- data.frame(x = rep(c(0, 1), length.out = n))
  s <- sim_surv(data = d, causes = list(a = list(baseline = "weibull", rate = 0.3, shape = 1.5, formula = ~ x, coef = 0.5),
                                        b = list(baseline = "gompertz", rate = 0.1, shape = -0.1),
                                        c = list(baseline = "loglogistic", location = 1, shape = 0.7, formula = ~ x, coef = -0.3)),
                seed = 12, rng = "core", times = c(0.5, 1, 2, 4))
  tr <- s@truth; dd <- as.data.frame(s)
  expect_equal(dim(tr$cif), c(2L, 4L, 3L))
  expect_equal(dimnames(tr$cif)[[3]], c("a", "b", "c"))
  for (r in 1:2) for (j in seq_along(tr$times)) {
    g <- dd[dd$x == tr$at$x[r], ]
    se <- sqrt(0.25 / nrow(g))
    for (k in 1:3) expect_lt(abs(mean(g$time <= tr$times[j] & g$status == k) - tr$cif[r, j, k]), 4.5 * se)
    expect_lt(abs(mean(g$time > tr$times[j]) - tr$survival[r, j]), 4.5 * se)
    expect_equal(sum(tr$cif[r, j, ]) + tr$survival[r, j], 1, tolerance = 2e-6)        # add up to one; quadrature of the cumulative incidence is accurate to about 1e-7 (hazards with a non-smooth start)
  }
})

test_that("restricted mean and survival of the truth equal their closed forms", {
  skip_on_cran()
  s <- sim_surv(n = 10, causes = list(list(baseline = "exponential", rate = 0.5), list(baseline = "exponential", rate = 0.25)), tau = 3, times = c(1, 2, 3), seed = 1, rng = "core")
  tr <- s@truth
  expect_equal(tr$survival[1, ], exp(-0.75 * c(1, 2, 3)), tolerance = 1e-12)
  expect_equal(tr$rmst, (1 - exp(-0.75 * 3)) / 0.75, tolerance = 1e-10)
  expect_equal(unname(tr$cif[1, 3, 1]), 0.5 / 0.75 * (1 - exp(-0.75 * 3)), tolerance = 1e-10)
  expect_equal(unname(tr$cif[1, , 2]), 0.25 / 0.75 * (1 - exp(-0.75 * c(1, 2, 3))), tolerance = 1e-10)
})

test_that("censoring, administrative time, reproducibility and layout", {
  skip_on_cran()
  a <- sim_surv(n = 5000, causes = list(baseline = "exponential", rate = 0.5), censoring = list(baseline = "exponential", rate = 0.5), tau = 1.5, seed = 3, rng = "core")
  da <- as.data.frame(a)
  expect_true(all(da$time <= 1.5)); expect_true(all(da$status %in% 0:1))
  expect_lt(abs(mean(da$status == 1) - (1 - exp(-1.0 * 1.5)) / 2), 0.02)            # P(event before censoring and tau) = rate / (rate + crate) (1 - exp(-(rate + crate) tau))
  expect_equal(a@truth$latent$event[da$status == 1], da$time[da$status == 1])
  b <- sim_surv(n = 5000, causes = list(baseline = "exponential", rate = 0.5), censoring = list(baseline = "exponential", rate = 0.5), tau = 1.5, seed = 3, rng = "core")
  expect_identical(as.data.frame(a), as.data.frame(b))
  # the data of the first subjects do not depend on n
  s100 <- as.data.frame(sim_surv(n = 100, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2), seed = 5, rng = "core", truth = FALSE, tau = 50))
  s300 <- as.data.frame(sim_surv(n = 300, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2), seed = 5, rng = "core", truth = FALSE, tau = 50))
  expect_identical(s100, s300[1:100, ])
  # rng = "R": the session's generator governs, a seed leaves it as it was
  set.seed(7); r1 <- as.data.frame(sim_surv(n = 20, causes = list(baseline = "exponential", rate = 1), truth = FALSE))
  set.seed(7); r2 <- as.data.frame(sim_surv(n = 20, causes = list(baseline = "exponential", rate = 1), truth = FALSE))
  expect_identical(r1, r2)
  set.seed(8); u1 <- stats::runif(1); set.seed(8); invisible(sim_surv(n = 20, causes = list(baseline = "exponential", rate = 1), truth = FALSE, seed = 1)); expect_equal(stats::runif(1), u1)
  # print, summary, as.data.frame
  expect_output(print(a), "Simulated survival data: 5000 subjects")
  expect_output(summary(a), "Observed event times")
  expect_s3_class(as.data.frame(a), "data.frame")
  # the data are fitted by the package's own models
  d <- data.frame(x = rbinom(400, 1, 0.5))
  s <- sim_surv(data = d, causes = list(baseline = "weibull", rate = 0.3, shape = 1.4, formula = ~ x, coef = 0.5), censoring = list(baseline = "exponential", rate = 0.1), seed = 2, rng = "core")
  f <- cox(Event(time, status) ~ x, data = as.data.frame(s))
  expect_lt(abs(unname(coef(f)[["x"]]) - 0.5), 0.35)
})

test_that("invalid specifications stop with a message that names the problem", {
  skip_on_cran()
  ok <- list(baseline = "exponential", rate = 1)
  expect_error(sim_surv(causes = ok), "give 'n'")
  expect_error(sim_surv(n = 5, causes = list()), "'causes' must be")
  expect_error(sim_surv(n = 5, causes = list(baseline = "weibull", rate = 1)), "needs 'shape'")
  expect_error(sim_surv(n = 5, causes = list(baseline = "foo")), "must be one of")
  expect_error(sim_surv(n = 5, causes = list(baseline = "gompertz", scale = "AFT", rate = 1, shape = 1)), "PH only")
  expect_error(sim_surv(n = 5, causes = list(baseline = "exponential", rate = -1)), "positive")
  expect_error(sim_surv(n = 5, causes = list(baseline = "exponential", rate = 1, shape = 2)), "does not belong")
  expect_error(sim_surv(n = 5, causes = list(baseline = "exponential", rate = 1, coef = 1)), "no 'formula'")
  expect_error(sim_surv(data = data.frame(x = 1:3), causes = list(baseline = "exponential", rate = 1, formula = ~ x)), "'coef'")
  expect_error(sim_surv(data = data.frame(x = 1:3), causes = list(baseline = "exponential", rate = 1, formula = ~ x, coef = c(a = 1))), "names of 'coef'")
  expect_error(sim_surv(n = 5, causes = ok, seed = NULL, rng = "core"), "whole number")
  expect_error(sim_surv(n = 5, causes = ok, tau = -1), "positive")
  expect_error(sim_surv(n = 4, data = data.frame(x = 1:3), causes = ok), "differ")
  expect_error(sim_surv(n = 5, causes = list(baseline = "gompertz", rate = 1, shape = -3), seed = 1, rng = "core"), "never fail")
  expect_error(sim_surv(n = 5, causes = list(baseline = "gompertz", rate = 1, shape = -3), seed = 1, rng = "core", tau = 2, times = c(2, 1)), "increasing")
  expect_error(sim_surv(n = 5, causes = list(a = ok, a = ok), seed = 1, rng = "core"), "distinct")
  expect_error(sim_surv(n = 5, causes = list(baseline = "exponential", rate = 1, theta = 1, knots = 1)), "does not belong|needs")
  big <- data.frame(x = seq_len(80))
  expect_error(sim_surv(data = big, causes = list(baseline = "exponential", rate = 1, formula = ~ x, coef = 0.01), seed = 1, rng = "core"), "'truth_at' is needed")
  expect_no_error(sim_surv(data = big, causes = list(baseline = "exponential", rate = 1, formula = ~ x, coef = 0.01), seed = 1, rng = "core", truth_at = data.frame(x = c(1, 80))))
  dx <- data.frame(x = 1:3)
  cs <- function(f, ...) sim_surv(data = dx, causes = list(baseline = "exponential", rate = 1, formula = f, coef = 1, ...), seed = 1, rng = "core", truth = FALSE)
  expect_error(cs(~ x + offset(x)), "offset\\(\\) cannot be used in this formula; give the known term as the element 'offset'")
  expect_error(cs(~ .), "instead of the dot")
  expect_error(cs(~ x, tt = list(formula = ~ x + offset(x), g = "linear", coef = 1)), "offset")
  expect_no_error(cs(~ x, offset = ~ x))
  expect_error(sim_surv(data = dx, causes = list(scale = "cif", rho = -1, tau = 0.5, formula = ~ x + offset(x), coef = 0), seed = 1), "element 'offset'")
  expect_error(sim_surv(data = dx, causes = ok, censoring = cens_dependent(~ x + offset(x), 1, rate = 1), seed = 1), "offset")
  for (bad in list(NA, Inf, "a", TRUE, factor("a"), list(1), NULL)) expect_error(cens_dependent(~ x, bad), "'coef' must be finite numbers")
  expect_error(cens_dependent(~ x, 1, baseline = "table"), "must be one of")
  expect_error(cens_dependent(~ x, 1, baseline = "exponential", theta = c(0, 1)), "leave 'coef' out")
  a <- sim_surv(data = dx, causes = ok, censoring = cens_dependent(~ x, theta = c(log(0.2), 0.5)), seed = 1, rng = "core", truth = FALSE)
  b <- sim_surv(data = dx, causes = ok, censoring = cens_dependent(~ x, 0.5, rate = 0.2), seed = 1, rng = "core", truth = FALSE)
  expect_equal(a@data, b@data)
  for (bad in list(Inf, c(1, NA), matrix(1:2), list(1), NULL)) expect_error(sim_fixed(bad), "'values' must be a vector")
  expect_error(coef(sim_surv(n = 5, causes = ok, seed = 1, rng = "core")), "not defined")
  expect_error(predict(sim_surv(n = 5, causes = ok, seed = 1, rng = "core")), "not defined")
})

# ---- proportional subdistribution hazard (Fine and Gray 1999 sec. 6; Beyersmann et al. 2012 sec. 5.3.6)
.sd_spec <- function() list(
  a = list(scale = "subdistribution", plateau = 0.6, baseline = "exponential", rate = 1, formula = ~ z1 + z2, coef = c(1, -1)),
  b = list(baseline = "exponential", rate = 1, formula = ~ z1 + z2, coef = c(1, 1)))

test_that("subdistribution generator: empirical cumulative incidence equals the closed form of the book (eq. 5.59-5.61)", {
  skip_on_cran()
  set.seed(1); n <- 120000L
  d <- data.frame(z1 = rep(c(0, 1), each = n / 2)[sample(n)], z2 = rep(c(0, 1), n / 2)[sample(n)])
  s <- sim_surv(data = d, causes = .sd_spec(), seed = 7, rng = "core", times = c(0.2, 0.7, 1.5, 3, 6), tau = 50)
  dd <- as.data.frame(s); tr <- s@truth
  expect_equal(dim(tr$cif), c(4L, 5L, 2L))
  worst <- 0
  for (r in seq_len(nrow(tr$at))) {
    z1 <- tr$at$z1[r]; z2 <- tr$at$z2[r]; rr <- exp(1 * z1 - 1 * z2)
    f1 <- 1 - (1 - 0.6 * (1 - exp(-tr$times)))^rr
    f1inf <- 1 - (1 - 0.6)^rr
    f2 <- (1 - f1inf) * (1 - exp(-tr$times * exp(z1 + z2)))
    expect_equal(tr$cif[r, , 1], f1, tolerance = 1e-12)
    expect_equal(tr$cif[r, , 2], f2, tolerance = 1e-12)
    expect_equal(tr$survival[r, ], 1 - f1 - f2, tolerance = 1e-12)
    sel <- dd$z1 == z1 & dd$z2 == z2
    for (j in seq_along(tr$times)) for (k in 1:2) {
      e <- mean(dd$time[sel] <= tr$times[j] & dd$status[sel] == k); p <- tr$cif[r, j, k]
      worst <- max(worst, abs(e - p) / sqrt(p * (1 - p) / sum(sel)))
    }
  }
  expect_lt(worst, 4.5)                                  # 40 comparisons: a 4.5 standard error bound
  expect_true(all(dd$status %in% 1:2))                   # no censoring: everyone fails
})

test_that("subdistribution generator: Fine-Gray coefficients are recovered and the options work", {
  skip_on_cran()
  set.seed(2); n <- 6000L
  d <- data.frame(z1 = rbinom(n, 1, 0.5), z2 = rbinom(n, 1, 0.5))
  s <- sim_surv(data = d, causes = .sd_spec(), censoring = list(baseline = "exponential", rate = 0.15), seed = 3, rng = "core")
  f <- fg(Event(time, status) ~ z1 + z2, data = as.data.frame(s), cause = 1)
  cf <- coef(f)
  expect_lt(abs(unname(cf[["z1"]]) - 1), 0.25)
  expect_lt(abs(unname(cf[["z2"]]) + 1), 0.25)
  # reproducible, and the first m subjects do not depend on n
  s1 <- sim_surv(n = 50, causes = list(a = list(scale = "subdistribution", plateau = 0.5, baseline = "weibull", rate = 0.5, shape = 1.4),
                                       b = list(baseline = "weibull", rate = 0.3, shape = 0.8)), seed = 5, rng = "core")
  s2 <- sim_surv(n = 80, causes = list(a = list(scale = "subdistribution", plateau = 0.5, baseline = "weibull", rate = 0.5, shape = 1.4),
                                       b = list(baseline = "weibull", rate = 0.3, shape = 0.8)), seed = 5, rng = "core")
  expect_equal(as.data.frame(s1), as.data.frame(s2)[1:50, ])
  # a plateau limits the incidence: the proportion with cause 1 is the plateau (no covariates)
  big <- sim_surv(n = 40000, causes = list(a = list(scale = "subdistribution", plateau = 0.35, baseline = "weibull", rate = 0.5, shape = 1.4),
                                           b = list(baseline = "lognormal", location = 0, shape = 1)), seed = 6, rng = "core", truth = FALSE)
  pr <- mean(as.data.frame(big)$status == 1)
  expect_lt(abs(pr - 0.35), 4.5 * sqrt(0.35 * 0.65 / 40000))
  expect_output(print(s1), "proportional subdistribution hazard")
})

test_that("subdistribution generator: messages that name the problem (rule 13)", {
  skip_on_cran()
  base <- list(baseline = "exponential", rate = 1)
  ok <- c(list(scale = "subdistribution", plateau = 0.5), base)
  expect_error(sim_surv(n = 5, causes = list(a = ok), seed = 1, rng = "core"), "exactly two causes")
  expect_error(sim_surv(n = 5, causes = list(a = base, b = ok), seed = 1, rng = "core"), "first of exactly two")
  expect_error(sim_surv(n = 5, causes = list(a = ok, b = base, c = base), seed = 1, rng = "core"), "exactly two causes")
  expect_error(sim_surv(n = 5, causes = list(a = c(list(scale = "subdistribution"), base), b = base), seed = 1, rng = "core"), "plateau")
  expect_error(sim_surv(n = 5, causes = list(a = c(list(scale = "subdistribution", plateau = 1), base), b = base), seed = 1, rng = "core"), "plateau")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "subdistribution", plateau = 0.5), b = base), seed = 1, rng = "core"), "baseline G")
  expect_error(sim_surv(n = 5, causes = list(a = c(list(scale = "subdistribution", plateau = 0.5), list(baseline = "gompertz", rate = 1, shape = -3)), b = base),
                       seed = 1, rng = "core"), "proper distribution")
  expect_error(sim_surv(n = 5, causes = list(a = c(ok, list(coef = 1)), b = base), seed = 1, rng = "core"), "no 'formula'")
})

# ---- models of the cumulative incidence (directcif joint and constrained; Jeong and Fine 2006, 2007; Shi, Cheng and Jeong 2013)
.dc_gomp <- function(t, rho, tau) tau * (exp(rho * t) - 1) / rho
.dc_F <- function(t, rho, tau, eta, alpha) { u <- .dc_gomp(t, rho, tau); if (alpha == 0) 1 - exp(-exp(eta) * u) else 1 - (1 + alpha * exp(eta) * u)^(-1 / alpha) }

test_that("joint model of the cumulative incidence: truth equals the closed form and the data follow it (PH, PO and a numeric alpha)", {
  skip_on_cran()
  set.seed(4); n <- 100000L
  d <- data.frame(x = rep(c(0, 1), each = n / 2)[sample(n)])
  for (lk in list(c("PH", "PO"), c(0.5, 0.5))) {
    cz <- list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15, link = lk[[1]], formula = ~ x, coef = 0.7),
               b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.1, link = lk[[2]], formula = ~ x, coef = -0.4))
    s <- sim_surv(data = d, causes = cz, seed = 11, rng = "core", times = c(0.5, 1.5, 4, 9), tau = 60)
    tr <- s@truth; dd <- as.data.frame(s)
    al <- c(if (identical(lk[[1]], "PH")) 0 else if (identical(lk[[1]], "PO")) 1 else lk[[1]], if (identical(lk[[2]], "PH")) 0 else if (identical(lk[[2]], "PO")) 1 else lk[[2]])
    worst <- 0
    for (r in seq_len(nrow(tr$at))) {
      x <- tr$at$x[r]; sel <- dd$x == x
      for (j in seq_along(tr$times)) {
        f <- c(.dc_F(tr$times[j], -0.5, 0.15, 0.7 * x, al[1]), .dc_F(tr$times[j], -0.3, 0.1, -0.4 * x, al[2]))
        expect_equal(unname(tr$cif[r, j, ]), f, tolerance = 1e-12)
        for (k in 1:2) { e <- mean(dd$time[sel] <= tr$times[j] & dd$status[sel] == k); worst <- max(worst, abs(e - f[k]) / sqrt(f[k] * (1 - f[k]) / sum(sel))) }
      }
      expect_equal(unname(tr$plateau[r, ]), c(.dc_F(Inf, -0.5, 0.15, 0.7 * x, al[1]), .dc_F(Inf, -0.3, 0.1, -0.4 * x, al[2])), tolerance = 1e-12)
    }
    expect_lt(worst, 4.5)
    # subjects who never fail (the mass 1 - sum of the plateaus) are observed at tau as censored
    expect_true(all(dd$time[dd$status == 0] == 60))
  }
})

test_that("constrained model of the cumulative incidence: the remaining mass goes to the competing cause; directcif recovers the parameters", {
  skip_on_cran()
  set.seed(5); n <- 30000L
  d <- data.frame(x = rbinom(n, 1, 0.5), w = rnorm(n))
  cz <- list(a = list(scale = "cif", baseline = "mix_weibull", p = 0.5, lambda = 0.4, kappa = 1.3, link = "PH", formula = ~ x, coef = 0.5),
             b = list(scale = "cif_conditional", cond = "weibull", lambda = 0.3, kappa = 1.1, timing_formula = ~ w, timing_coef = 0.3))
  at <- data.frame(x = c(0, 1, 1), w = c(0, 0, 1))
  s <- sim_surv(data = d, causes = cz, seed = 6, rng = "core", tau = 40, truth_at = at, censoring = list(baseline = "exponential", rate = 0.05), times = c(1, 3, 10))
  tr <- s@truth
  expect_equal(unname(rowSums(tr$plateau)), rep(1, 3), tolerance = 1e-12)                      # the plateaus add up to one: no subject never fails
  F1inf <- 1 - (1 - 0.5)^exp(0.5 * at$x)
  expect_equal(unname(tr$plateau[, 1]), F1inf, tolerance = 1e-12)
  F0 <- 0.5 * (1 - exp(-(0.4 * 3)^1.3)); F1 <- 1 - (1 - F0)^exp(0.5 * at$x)
  G <- function(t, w) 1 - exp(-(0.3 * t * exp(-0.3 * w))^1.1)                                  # timing: time ratio exp(-eta' w) (accelerated failure time)
  expect_equal(unname(tr$cif[, 2, 1]), F1, tolerance = 1e-12)
  expect_equal(unname(tr$cif[, 2, 2]), (1 - F1inf) * G(3, at$w), tolerance = 1e-10)
  f <- directcif(Event(time, status) ~ x + w, data = as.data.frame(s), baseline = "mix_weibull", estimation = "constrained", cond = "weibull", timing = ~ w)
  cf <- coef(f)
  expect_lt(abs(unname(cf[["1:x"]]) - 0.5), 0.1)
  expect_lt(abs(unname(cf[["2:time_w"]]) - 0.3), 0.1)
  expect_lt(abs(unname(cf[["1:log_lambda"]]) - log(0.4)), 0.12)
})

test_that("models of the cumulative incidence: reproducible, independent of n for the first subjects, and messages (rule 13)", {
  skip_on_cran()
  cz <- list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15), b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.1))
  a <- sim_surv(n = 30, causes = cz, seed = 5, rng = "core", tau = 5); b <- sim_surv(n = 70, causes = cz, seed = 5, rng = "core", tau = 5)
  expect_equal(as.data.frame(a), as.data.frame(b)[1:30, ])
  expect_output(print(a), "model of the cumulative incidence (joint)", fixed = TRUE)
  big <- list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.9), b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.9))
  expect_error(sim_surv(n = 5, causes = big, seed = 1, rng = "core", tau = 5), "add up to more than 1")
  expect_error(sim_surv(n = 5, causes = c(cz[1], list(b = list(baseline = "weibull", rate = 1, shape = 1))), seed = 1, rng = "core"), "every cause of a joint model|scale = \"cif\" is given to every cause")
  expect_error(sim_surv(n = 5, causes = list(a = c(cz$a, link = "GOR"), b = cz$b), seed = 1, rng = "core"), "needs its value")
  expect_error(sim_surv(n = 5, causes = list(a = c(cz$a, link = -1), b = cz$b), seed = 1, rng = "core"), "alpha")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5), b = cz$b), seed = 1, rng = "core"), "needs 'tau'")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "cif", baseline = "mix_weibull", p = 1.2, lambda = 1, kappa = 1), b = cz$b), seed = 1, rng = "core"), "plateau")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "cif", baseline = "spline", rho = 1), b = cz$b), seed = 1, rng = "core"), "knots")
  expect_no_error(sim_surv(n = 5, causes = list(a = cz$a, b = list(scale = "cif_conditional", cond = "weibull", lambda = 1, kappa = 1)), seed = 1, rng = "core"))
  con <- list(a = list(scale = "cif", baseline = "weibull", lambda = 0.4, kappa = 1.3), b = list(scale = "cif_conditional", cond = "weibull", lambda = 0.3, kappa = 1.1))
  expect_error(sim_surv(n = 5, causes = con, seed = 1, rng = "core"), "plateau")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15),
                                             b = list(scale = "cif_conditional", cond = "foo")), seed = 1, rng = "core"), "'cond'")
  expect_error(sim_surv(n = 5, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15), b = list(scale = "cif_conditional", cond = "weibull", lambda = 1)), seed = 1, rng = "core"), "needs 'kappa'")
})

test_that("models of the cumulative incidence: F_k(T) / F_k(Inf) of the generated times is uniform for every baseline and link (the inversion is exact)", {
  skip_on_cran()
  cfg <- list(
    list(baseline = "gompertz", rho = -0.5, tau = 0.5),
    list(baseline = "gompertz", rho = 0.3, tau = 0.2),
    list(baseline = "gompertz3", rho = -0.4, tau = 0.5, zeta = 0.3),
    list(baseline = "weibull", lambda = 0.3, kappa = 1.4),
    list(baseline = "mix_weibull", p = 0.6, lambda = 0.5, kappa = 1.2),
    list(baseline = "mix_loglogistic", p = 0.5, lambda = 0.4, kappa = 2),
    list(baseline = "mix_lognormal", p = 0.7, mu = 0.5, sigma = 0.6),
    list(baseline = "logistic3", b = 1.2, c = 2, p = 0.6),
    list(baseline = "spline", theta = c(-2, 1.5, 0.1), knots = c(-2, 0, 2.5)))
  links <- list("PH", "PO", 0.5)
  for (i in seq_along(cfg)) for (lk in links) {
    cz <- list(a = c(list(scale = "cif", link = lk), cfg[[i]]))
    s <- sim_surv(n = 3000, causes = cz, seed = 100 + i, rng = "core", tau = 1e17, truth = FALSE)
    d <- as.data.frame(s); tt <- sort(d$time[d$status == 1])
    expect_gt(length(tt), 500)
    tr <- sim_surv(n = 5, causes = cz, seed = 1, rng = "core", tau = 1e17, times = tt, tmax = max(tt))@truth
    u <- tr$cif[1, , 1] / tr$plateau[1, 1]
    expect_gt(suppressWarnings(stats::ks.test(u, "punif")$p.value), 1e-3, label = paste(cfg[[i]]$baseline, lk))
  }
})

# ---- stage SIM2, slice 1: covariates drawn by the core, Gaussian copula, tied times ----

test_that("covariates: marginals, correlation of the Gaussian copula, independence of n, reproducibility (SIM2 slice 1)", {
  skip_on_cran()
  cz <- list(baseline = "weibull", rate = 0.2, shape = 1.1, formula = ~ age + sex + g, coef = c(0.02, 0.5, 0.3, -0.2))
  cv <- list(age = sim_normal(60, 10), sex = sim_binary(0.3), g = sim_categorical(c("a", "b", "c"), c(0.5, 0.3, 0.2)), u = sim_uniform(1, 3))
  n <- 20000L
  # average of several seeds: each statistic within 4 Monte Carlo standard errors
  st <- sapply(1:6, function(sd) {
    x <- as.data.frame(sim_surv(n = n, causes = cz, covariates = cv, seed = sd, rng = "core", truth = FALSE, tau = 10))
    c(m_age = mean(x$age), s_age = stats::sd(x$age), p_sex = mean(x$sex), p_b = mean(x$g == "b"), p_c = mean(x$g == "c"), m_u = mean(x$u), v_u = stats::var(x$u))
  })
  mm <- rowMeans(st)
  expect_lt(abs(mm[["m_age"]] - 60), 4 * 10 / sqrt(6 * n))
  expect_lt(abs(mm[["s_age"]] - 10), 4 * 10 / sqrt(2 * 6 * n))
  expect_lt(abs(mm[["p_sex"]] - 0.3), 4 * sqrt(0.21 / (6 * n)))
  expect_lt(abs(mm[["p_b"]] - 0.3), 4 * sqrt(0.21 / (6 * n)))
  expect_lt(abs(mm[["p_c"]] - 0.2), 4 * sqrt(0.16 / (6 * n)))
  expect_lt(abs(mm[["m_u"]] - 2), 4 * sqrt(1 / 3 / (6 * n)))
  expect_lt(abs(mm[["v_u"]] - 1 / 3), 0.01)
  # Gaussian copula: normal with normal has the correlation cor; normal with uniform cor * sqrt(3 / pi)
  x <- as.data.frame(sim_surv(n = 60000, causes = cz, covariates = cv, cor = 0.6, seed = 21, rng = "core", truth = FALSE, tau = 10))
  expect_lt(abs(stats::cor(x$age, x$u) - 0.6 * sqrt(3 / pi)), 0.012)
  y <- as.data.frame(sim_surv(n = 60000, causes = list(baseline = "exponential", rate = 1), covariates = list(a = sim_normal(), b = sim_normal(2, 3)),
                              cor = matrix(c(1, -0.5, -0.5, 1), 2), seed = 22, rng = "core", truth = FALSE, tau = 10))
  expect_lt(abs(stats::cor(y$a, y$b) + 0.5), 0.012)
  expect_lt(abs(stats::sd(y$b) - 3), 0.04)
  # the covariates of the first subjects do not depend on n (rng = "core") and the call is reproducible
  a1 <- as.data.frame(sim_surv(n = 100, causes = cz, covariates = cv, seed = 3, rng = "core", truth = FALSE, tau = 10))
  a2 <- as.data.frame(sim_surv(n = 40, causes = cz, covariates = cv, seed = 3, rng = "core", truth = FALSE, tau = 10))
  expect_equal(a1[1:40, ], a2, ignore_attr = TRUE)
  a3 <- as.data.frame(sim_surv(n = 100, causes = cz, covariates = cv, seed = 3, rng = "core", truth = FALSE, tau = 10))
  expect_identical(a1, a3)
  # R's generator: set.seed governs, and the session's state is left alone when a seed is given
  set.seed(5); b1 <- as.data.frame(sim_surv(n = 30, causes = cz, covariates = cv, truth = FALSE, tau = 10))
  set.seed(5); b2 <- as.data.frame(sim_surv(n = 30, causes = cz, covariates = cv, truth = FALSE, tau = 10))
  expect_identical(b1, b2)
  # a categorical covariate is a factor with the given levels (first level = reference); the truth is at the reference row
  s <- sim_surv(n = 50, causes = cz, covariates = cv, seed = 1, rng = "core", tau = 10)
  expect_identical(levels(as.data.frame(s)$g), c("a", "b", "c"))
  expect_equal(s@truth$at$age, 60); expect_equal(s@truth$at$sex, 0); expect_equal(s@truth$at$u, 2); expect_identical(as.character(s@truth$at$g), "a")
  expect_match(paste(utils::capture.output(print(s)), collapse = "\n"), "Covariates drawn: age, sex, g, u")
  # the truth at the reference row is the cumulative incidence of the covariate-adjusted model: 1 - exp(-rate exp(eta) t^shape)
  tt <- s@truth$times[10]
  expect_equal(s@truth$survival[1, 10], exp(-0.2 * exp(0.02 * 60) * tt^1.1), tolerance = 1e-6)
})

test_that("covariates: fixed values and user functions, and the messages (SIM2 slice 1)", {
  skip_on_cran()
  cz <- list(baseline = "exponential", rate = 0.5, formula = ~ z + w, coef = c(0.4, -0.1))
  s <- sim_surv(n = 60, causes = cz, covariates = list(z = sim_fixed(rep(0:1, 30)), w = function(n) seq_len(n) / n), seed = 1, rng = "core", tau = 8, truth_at = data.frame(z = 1, w = 0.5))
  x <- as.data.frame(s)
  expect_equal(x$z, rep(0:1, 30)); expect_equal(x$w, (1:60) / 60)
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = sim_fixed(1:3), w = sim_binary(.5)), seed = 1, rng = "core", tau = 8), "must give 5 values")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = function(n) rep(NA_real_, n), w = sim_binary(.5)), seed = 1, rng = "core", tau = 8), "without missing")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(sim_binary(.5)), seed = 1, rng = "core", tau = 8), "named list")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = 1, w = sim_binary(.5)), seed = 1, rng = "core", tau = 8), "specification")
  expect_error(sim_surv(n = 5, causes = cz, data = data.frame(z = 1:5, w = 1), covariates = list(z = sim_binary(.5)), seed = 1, rng = "core", tau = 8), "not both")
  expect_error(sim_surv(causes = cz, covariates = list(z = sim_binary(.5)), seed = 1, rng = "core", tau = 8), "needs 'n'")
  expect_error(sim_surv(n = 5, causes = cz, cor = 0.3, seed = 1, rng = "core", tau = 8), "give 'covariates' too")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = sim_binary(.5), w = sim_normal()), cor = matrix(c(1, 2, 2, 1), 2), seed = 1, rng = "core", tau = 8), "refused")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = sim_binary(.5), w = sim_normal()), cor = matrix(1, 3, 3), seed = 1, rng = "core", tau = 8), "2 x 2")
  expect_error(sim_surv(n = 5, causes = cz, covariates = list(z = sim_fixed(1:5), w = function(n) 1:n), cor = 0.3, seed = 1, rng = "core", tau = 8), "at least one covariate drawn")
  expect_error(sim_binary(1.5), "probability"); expect_error(sim_normal(0, -1), "positive"); expect_error(sim_uniform(2, 1), "below")
  expect_error(sim_categorical(1), "at least two"); expect_error(sim_categorical(c("a", "b"), c(.5, .6)), "summing to 1"); expect_error(sim_fixed(c(1, NA)), "missing")
  expect_identical(levels(as.data.frame(sim_surv(n = 20, covariates = list(z = sim_categorical(3), w = sim_binary(.5)), seed = 1, rng = "core", tau = 8, truth = FALSE,
                                                      causes = list(baseline = "exponential", rate = 0.5)))$z), c("1", "2", "3"))
})

test_that("tied times: ceiling to a grid or rounding, never 0, capped at tau, by the core (SIM2 slice 1)", {
  skip_on_cran()
  cz <- list(baseline = "weibull", rate = 0.4, shape = 1.3)
  raw <- as.data.frame(sim_surv(n = 500, causes = cz, seed = 4, rng = "core", tau = 3, truth = FALSE))
  g <- as.data.frame(sim_surv(n = 500, causes = cz, seed = 4, rng = "core", tau = 3, round = list(step = 0.25), truth = FALSE))
  expect_equal(g$time, pmin(ceiling(raw$time / 0.25) * 0.25, 3)); expect_identical(g$status, raw$status)
  expect_gt(sum(duplicated(g$time[g$status == 1])), 100)
  r2 <- as.data.frame(sim_surv(n = 500, causes = cz, seed = 4, rng = "core", tau = 3, round = list(digits = 1), truth = FALSE))
  expect_equal(r2$time, pmin(pmax(round(raw$time, 1), 0.1), 3))
  expect_true(all(r2$time > 0))
  # the generators of the cumulative incidence accept it too
  s <- sim_surv(n = 300, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.5, link = "PH")), seed = 2, rng = "core", tau = 4, round = list(step = 0.5), truth = FALSE)
  expect_true(all(as.data.frame(s)$time %% 0.5 == 0))
  expect_error(sim_surv(n = 5, causes = cz, round = list(step = -1), seed = 1, rng = "core", tau = 3), "positive")
  expect_error(sim_surv(n = 5, causes = cz, round = list(step = 1, digits = 1), seed = 1, rng = "core", tau = 3), "one of")
  expect_error(sim_surv(n = 5, causes = cz, round = list(by = 1), seed = 1, rng = "core", tau = 3), "round")
  expect_error(sim_surv(n = 5, causes = cz, round = list(digits = 0.5), seed = 1, rng = "core", tau = 3), "whole number")
})

test_that("censoring mechanisms: the earliest of independent mechanisms wins, drawn by the core (SIM2 slice 2)", {
  skip_on_cran()
  cz <- list(baseline = "exponential", rate = 0.02)                       # events late, so that censoring dominates
  one <- function(m, n = 40000, seed = 3, ...) sim_surv(n = n, causes = cz, censoring = m, seed = seed, rng = "core", truth = FALSE, ...)
  lat <- function(s) s@truth$latent$censoring
  # each mechanism has its distribution (Kolmogorov-Smirnov against the exact distribution)
  u <- lat(one(cens_uniform(2, 6))); expect_gt(ks.test(u, "punif", 2, 6)$p.value, 0.001); expect_true(all(u >= 2 & u <= 6))
  e <- lat(one(cens_exponential(0.3))); expect_gt(ks.test(e, "pexp", 0.3)$p.value, 0.001)
  w <- lat(one(cens_weibull(shape = 1.7, scale = 4))); expect_gt(ks.test(w, "pweibull", 1.7, 4)$p.value, 0.001)
  # the minimum of independent mechanisms: S = product of the survival functions
  m <- lat(one(list(cens_uniform(0, 10), cens_exponential(0.2))))
  expect_gt(ks.test(m, function(q) 1 - (1 - punif(q, 0, 10)) * exp(-0.2 * q))$p.value, 0.001)
  # administrative(time) is a lower horizon, combined with tau (the smaller applies)
  s <- one(cens_administrative(3), tau = 5); expect_equal(max(as.data.frame(s)$time), 3)
  s <- one(list(cens_administrative(8), cens_exponential(0.05)), tau = 5); expect_lte(max(as.data.frame(s)$time), 5)
  # observed proportion censored against its closed form: P(C < T) = int 0.3 e^-0.3c e^-0.02c dc  for a rate 0.02 event and a rate 0.3 censoring
  d <- as.data.frame(one(cens_exponential(0.3), n = 60000)); expect_equal(mean(d$status == 0), 0.3 / 0.32, tolerance = 0.01)
  # censoring depending on a covariate
  zz <- data.frame(z = rep(0:1, 20000))
  sd <- sim_surv(data = zz, causes = cz, censoring = cens_dependent(~ z, 1, baseline = "exponential", rate = 0.1), seed = 5, rng = "core", truth = FALSE)
  rt <- tapply(as.data.frame(sd)$status == 0, zz$z, mean); expect_equal(as.vector(rt), c(0.1 / 0.12, 0.1 * exp(1) / (0.1 * exp(1) + 0.02)), tolerance = 0.01)
  # a user function of n, and of n and data
  f <- one(function(n) rep(2, n), n = 50); expect_true(all(as.data.frame(f)$time <= 2))
  g <- sim_surv(data = zz[1:50, , drop = FALSE], causes = cz, censoring = function(n, data) 1 + data$z, seed = 1, rng = "core", truth = FALSE)
  expect_true(all(as.data.frame(g)$time <= 2))
  # truth is unchanged by independent censoring; same seed gives the same data; the single-model list of SIM1 is still accepted
  a <- one(cens_exponential(0.3), n = 20, tau = 4); b <- one(cens_exponential(0.3), n = 20, tau = 4)
  expect_identical(as.data.frame(a), as.data.frame(b)); expect_equal(a@truth$survival, one(NULL, n = 20, tau = 4)@truth$survival)
  old <- sim_surv(n = 20, causes = cz, censoring = list(baseline = "exponential", rate = 0.3), seed = 1, rng = "core", tau = 4); expect_s7_class(old, SurvX:::SurvXSim)
  # every generator accepts it: competing causes, subdistribution, cumulative incidence
  cc <- list(a = list(baseline = "weibull", rate = 0.1, shape = 1.2), b = list(baseline = "exponential", rate = 0.05))
  s1 <- sim_surv(n = 500, causes = cc, censoring = list(cens_uniform(0, 8), cens_exponential(0.1)), seed = 2, rng = "core"); expect_gt(mean(as.data.frame(s1)$status == 0), 0.2)
  sdl <- list(a = list(scale = "subdistribution", plateau = 0.6, baseline = "exponential", rate = 1), b = list(baseline = "exponential", rate = 1))
  s2 <- sim_surv(n = 500, causes = sdl, censoring = cens_exponential(0.5), seed = 2, rng = "core", tau = 6); expect_true(any(as.data.frame(s2)$status == 0))
  s3 <- sim_surv(n = 500, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.5, link = "PH")), censoring = cens_uniform(0, 5), seed = 2, rng = "core")
  expect_true(any(as.data.frame(s3)$status == 0) && max(as.data.frame(s3)$time) <= 5)
  expect_match(capture.output(print(s1))[1L], "censoring \\(uniform, exponential\\)")
  # messages
  expect_error(cens_uniform(5, 2), "above"); expect_error(cens_exponential(-1), "positive"); expect_error(cens_weibull(1, 0), "positive")
  expect_error(cens_administrative(Inf), "positive"); expect_error(cens_dependent(y ~ x, 1), "one-sided")
  expect_error(one(function(n) 1:3, n = 10), "censoring mechanism 1 \\(function\\)")
  expect_error(one(list(cens_exponential(1), cz)), "mixes")
  expect_error(one(7), "must be a list")
  expect_error(one(cens_dependent(~ q, 1)), "mechanism 1 \\(dependent\\)")
  expect_error(one(cens_dependent(~ z, c(1, 2)), n = 5), "mechanism 1")
})

test_that("rule 13: data with drawn covariates and ties go to the model functions of the package (SIM2 slice 1)", {
  skip_on_cran(); skip_if_not_installed("survival")
  s <- sim_surv(n = 1500, causes = list(a = list(baseline = "weibull", rate = 0.15, shape = 1.2, formula = ~ age + sex + g, coef = c(0.02, 0.5, 0.3, -0.2)),
                                        b = list(baseline = "exponential", rate = 0.1)),
                covariates = list(age = sim_normal(0, 1), sex = sim_binary(0.5), g = sim_categorical(c("a", "b", "c"), c(0.5, 0.3, 0.2))),
                round = list(step = 0.1), tau = 6, seed = 7, rng = "core", truth = FALSE)
  d <- as.data.frame(s)
  d$ev <- as.integer(d$status == 1)
  f <- cox(Event(time, ev) ~ age + sex + g, data = d)
  expect_equal(unname(coef(f)[1:2]), c(0.02, 0.5), tolerance = 0.4)
  expect_equal(unname(coef(f)["gb"]), 0.3, tolerance = 0.5)
  expect_equal(nrow(as.data.frame(d)), 1500L)
})

test_that("delayed entry (SIM2 slice 3): left truncation by redrawing, truth unchanged, corrected estimators recover it", {
  skip_if_not_installed("survival")
  cz <- list(baseline = "weibull", rate = 0.1, shape = 1.2, formula = ~ x, coef = 0.5)
  s <- sim_surv(n = 4000, causes = cz, covariates = list(x = sim_binary(0.4)), entry = cens_uniform(0, 3), censoring = cens_exponential(0.05),
                times = c(1, 2, 5, 10), tmax = 10, seed = 1, rng = "core")
  d <- as.data.frame(s)
  expect_equal(nrow(d), 4000L); expect_identical(names(d)[1:3], c("entry", "time", "status"))
  expect_true(all(d$time > d$entry)); expect_true(all(d$entry >= 0 & d$entry <= 3))
  expect_gt(s@settings$discarded, 0L); expect_equal(s@settings$n, 4000L)
  expect_equal(nrow(s@truth$latent), 4000L)
  expect_match(capture.output(print(s))[3L], "Delayed entry \\(left truncation, uniform\\): 4000 observed")
  # the truncation-corrected Kaplan-Meier estimate recovers the untruncated truth
  f <- survival::survfit(survival::Surv(entry, time, status > 0) ~ 1, data = d[d$x == 0, ])
  km <- summary(f, times = c(2, 5))$surv
  expect_lt(max(abs(km - s@truth$survival[1, c(2, 3)])), 0.06)   # sd of the error 0.018 and 0.013 over 40 seeds, mean 0.001 and 0.002
  # the proportion observed equals its closed form for an exponential event and exponential entry: P(T > E) = r / (r + q)
  s2 <- sim_surv(n = 3000, causes = list(baseline = "exponential", rate = 0.5), entry = cens_exponential(0.25), seed = 2, rng = "core", truth = FALSE)
  expect_equal(3000 / s2@settings$generated, 1 / 3, tolerance = 0.05)   # P(T > E) = q / (q + r) with E rate q = 0.25, T rate r = 0.5
  # reproducible; rng = "R"; user function; ties
  a <- sim_surv(n = 60, causes = list(baseline = "exponential", rate = 0.2), entry = cens_exponential(0.5), seed = 3)
  b <- sim_surv(n = 60, causes = list(baseline = "exponential", rate = 0.2), entry = cens_exponential(0.5), seed = 3)
  expect_identical(a@data, b@data)
  f2 <- sim_surv(n = 100, causes = list(baseline = "exponential", rate = 0.2), entry = function(n) stats::rexp(n, 1), round = list(digits = 1), seed = 2)
  expect_true(all(f2@data$time > f2@data$entry)); expect_true(all(abs(f2@data$time * 10 - round(f2@data$time * 10)) < 1e-9))
  # entry that depends on a covariate, and administrative cut
  s3 <- sim_surv(n = 300, causes = cz, covariates = list(x = sim_binary(0.5)), entry = cens_dependent(~ x, 0.8, baseline = "weibull", shape = 2, rate = 0.1),
                 tau = 8, seed = 4, rng = "core", truth = FALSE)
  expect_true(all(s3@data$time > s3@data$entry)); expect_lte(max(s3@data$time), 8)
  # works with the model functions
  d$ev <- as.integer(d$status == 1)
  fit <- cox(Event(time, ev, entry = entry) ~ x, data = d)
  expect_equal(unname(coef(fit)), 0.5, tolerance = 0.15)
  # messages
  expect_error(sim_surv(data = data.frame(x = 1:5), causes = cz, entry = cens_uniform(0, 1)), "not offered with 'data'")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = sim_fixed(1:20)), entry = cens_uniform(0, 1)), "sim_fixed")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = sim_binary(0.5)), entry = 5), "must be a mechanism")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = sim_binary(0.5)), entry = cens_administrative(2)), "study end")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = sim_binary(0.5)), entry = function(n) rep(-1, n)), "non-negative")
  expect_error(sim_surv(causes = cz, covariates = list(x = sim_binary(0.5)), entry = cens_uniform(0, 1)), "needs 'n'")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = sim_binary(0.5)), entry = cens_uniform(100, 200), tau = 5, seed = 1), "fewer than 0.1%")
  expect_error(sim_surv(n = 20, causes = cz, covariates = list(x = function(n) rep(1, n)), entry = cens_uniform(0, 1), seed = 1), "truth_at")
})

test_that("sim_surv() censoring groups (censoring_strata)", {
  ev <- list(baseline = "exponential", rate = 0.02)
  cov <- list(g = sim_categorical(c("a", "b")))
  n <- 40000
  s <- sim_surv(n = n, causes = ev, covariates = cov, censoring = list(a = cens_exponential(0.3), b = cens_exponential(0.05)),
                censoring_strata = ~ g, seed = 1, rng = "core", truth = FALSE)
  d <- as.data.frame(s); cl <- s@truth$latent$censoring
  # each group follows its own exponential law (Kolmogorov-Smirnov) and the proportion censored matches P(C < T) = q / (q + r)
  expect_gt(suppressWarnings(ks.test(cl[d$g == "a"], "pexp", 0.3)$p.value), 0.001)
  expect_gt(suppressWarnings(ks.test(cl[d$g == "b"], "pexp", 0.05)$p.value), 0.001)
  expect_equal(mean(d$status[d$g == "a"] == 0), 0.3 / 0.32, tolerance = 0.02)
  expect_equal(mean(d$status[d$g == "b"] == 0), 0.05 / 0.07, tolerance = 0.03)
  # a group without censoring, a list of mechanisms, a group-specific administrative cut, reproducibility
  s2 <- sim_surv(n = 4000, causes = ev, covariates = cov, censoring = list(a = NULL, b = list(cens_uniform(0, 10), cens_administrative(5))),
                 censoring_strata = ~ g, seed = 2, rng = "core", truth = FALSE)
  d2 <- as.data.frame(s2)
  expect_true(all(d2$status[d2$g == "a"] == 1)); expect_lte(max(d2$time[d2$g == "b"]), 5)
  s3 <- sim_surv(n = 4000, causes = ev, covariates = cov, censoring = list(a = NULL, b = list(cens_uniform(0, 10), cens_administrative(5))),
                 censoring_strata = ~ g, seed = 2, rng = "core", truth = FALSE)
  expect_identical(s2@data, s3@data)
  # numeric grouping variable, data frame input, user function inside a group, competing risks, entry
  dat <- data.frame(z = rep(1:2, 50))
  s4 <- sim_surv(data = dat, causes = list(ev, list(baseline = "exponential", rate = 0.01)), censoring = list(`1` = cens_exponential(1), `2` = function(n) rep(Inf, n)),
                 censoring_strata = ~ z, seed = 3, rng = "core", truth = FALSE)
  expect_true(all(as.data.frame(s4)$status[dat$z == 2] > 0))
  s5 <- sim_surv(n = 300, causes = ev, covariates = cov, censoring = list(a = cens_exponential(0.3), b = NULL), censoring_strata = ~ g,
                 entry = cens_exponential(0.5), seed = 4, rng = "core", truth = FALSE)
  expect_true(all(s5@data$time > s5@data$entry)); expect_equal(nrow(s5@data), 300)
  # messages
  expect_error(sim_surv(n = 20, causes = ev, covariates = cov, censoring_strata = ~ g), "needs 'censoring'")
  expect_error(sim_surv(n = 20, causes = ev, censoring = list(a = NULL), censoring_strata = ~ g), "needs covariates")
  expect_error(sim_surv(n = 20, causes = ev, covariates = cov, censoring = list(a = NULL), censoring_strata = ~ g, seed = 1), "no entry for the group")
  expect_error(sim_surv(n = 20, causes = ev, covariates = cov, censoring = list(cens_exponential(1)), censoring_strata = ~ g, seed = 1), "named list")
  expect_error(sim_surv(n = 20, causes = ev, covariates = cov, censoring = list(a = NULL, b = NULL), censoring_strata = "g", seed = 1), "one-sided formula")
  expect_error(sim_surv(n = 20, causes = ev, covariates = cov, censoring = list(a = NULL, b = NULL), censoring_strata = ~ nope, seed = 1), "censoring_strata")
  expect_warning(sim_surv(n = 20, causes = ev, covariates = cov, censoring = list(a = NULL, b = NULL, c = NULL), censoring_strata = ~ g, seed = 1, truth = FALSE), "do not occur")
})

# clusters, frailty and informative censoring (stage SIM2, slice 4)
test_that("sim_surv(cluster =, frailty =): moments, marginal law, within-cluster association, causes, informative censoring, reproducibility, messages", {
  skip_on_cran()
  th <- 0.8; lam <- 0.5; ev <- list(baseline = "exponential", rate = lam)
  s <- sim_surv(causes = ev, cluster = c(20000, 4), frailty = list(dist = "gamma", variance = th), tau = 50, seed = 11, rng = "core", truth = FALSE)
  d <- as.data.frame(s); z <- s@truth$latent$frailty; tl <- s@truth$latent$event
  expect_identical(names(d)[1:3], c("time", "status", "cluster")); expect_equal(nrow(d), 80000L); expect_identical(range(d$cluster), c(1L, 20000L))
  expect_true(all(z[seq(1, 80000, 4)] == z[seq(2, 80000, 4)]))                       # one frailty per cluster
  expect_lt(abs(mean(z) - 1), 0.02); expect_lt(abs(stats::var(z) - th), 0.03)
  expect_gt(ks_p(tl, function(t) 1 - (1 + th * lam * t)^(-1 / th)), 1e-3)             # marginal law (Clayton 1978)
  tt <- matrix(tl, ncol = 4, byrow = TRUE)
  expect_lt(abs(stats::cor(tt[, 1], tt[, 2], method = "kendall") - th / (th + 2)), 0.01)
  expect_identical(s@truth$frailty$dist, "gamma"); expect_match(paste(capture.output(print(s)), collapse = "\n"), "Frailty: gamma")
  # log-normal and subject level
  s2 <- sim_surv(causes = ev, n = 50000, frailty = list(dist = "lognormal", variance = th), tau = 50, seed = 3, rng = "core", truth = FALSE)
  z2 <- s2@truth$latent$frailty
  expect_lt(abs(mean(z2) - 1), 0.02); expect_lt(abs(stats::var(z2) - th), 0.05); expect_false("cluster" %in% names(as.data.frame(s2)))
  expect_gt(ks_p(log(z2), function(x) stats::pnorm(x, -log1p(th) / 2, sqrt(log1p(th)))), 1e-3)
  # one frailty per cause, correlated by a Gaussian copula
  s3 <- sim_surv(causes = list(a = list(baseline = "exponential", rate = .3), b = list(baseline = "weibull", rate = .2, shape = 1.3)), n = 40000,
                 frailty = list(dist = "lognormal", variance = .5, shared_across_causes = FALSE, cor = .6), tau = 50, seed = 4, rng = "core")
  l3 <- s3@truth$latent; expect_lt(abs(stats::cor(log(l3$frailty_a), log(l3$frailty_b)) - .6), 0.02)
  expect_equal(dim(s3@truth$cif)[3], 2L)
  # a covariate and the conditional truth: the truth is the conditional one (frailty one)
  s4 <- sim_surv(causes = list(baseline = "weibull", rate = .3, shape = 1.2, formula = ~x, coef = 0.7), covariates = list(x = sim_binary(.5)), cluster = c(50, 4),
                 frailty = list(variance = .6), tau = 5, seed = 5, rng = "core")
  expect_equal(s4@truth$survival[1, ], exp(-.3 * s4@truth$times^1.2), tolerance = 1e-10)
  # reproducibility and the cluster given by a formula
  expect_identical(sim_surv(causes = ev, cluster = c(10, 3), frailty = list(variance = 1), tau = 9, seed = 1, rng = "core")@data,
                   sim_surv(causes = ev, cluster = c(10, 3), frailty = list(variance = 1), tau = 9, seed = 1, rng = "core")@data)
  dat <- data.frame(centre = rep(c("a", "b", "c"), c(5, 10, 20)))
  s5 <- sim_surv(data = dat, causes = ev, cluster = ~ centre, frailty = list(variance = 1), tau = 9, seed = 2, rng = "core", truth = FALSE)
  zz <- s5@truth$latent$frailty; expect_equal(length(unique(zz)), 3L); expect_equal(s5@settings$clusters[["size_max"]], 20L)
  # cluster without frailty: ids only
  s6 <- sim_surv(causes = ev, cluster = c(5, 4), tau = 9, seed = 2, rng = "core", truth = FALSE)
  expect_equal(nrow(s6@data), 20L); expect_null(s6@truth$frailty)
  # informative censoring: Kaplan-Meier converges to its closed-form limit, not to the truth
  mu <- 0.4
  s7 <- sim_surv(causes = ev, n = 150000, frailty = list(variance = th), censoring = cens_informative(mu), tau = 8, seed = 5, rng = "core", truth = FALSE)
  d7 <- as.data.frame(s7); expect_match(paste(capture.output(print(s7)), collapse = "\n"), "informative censoring")
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = d7); km <- summary(fit, times = 2)$surv
  expect_lt(abs(km - (1 + th * (lam + mu) * 2)^(-lam / (th * (lam + mu)))), 0.006); expect_gt(abs(km - (1 + th * lam * 2)^(-1 / th)), 0.03)
  # strength 0 is independent censoring
  s8 <- sim_surv(causes = ev, n = 100000, frailty = list(variance = th), censoring = cens_informative(mu, strength = 0), tau = 8, seed = 6, rng = "core", truth = FALSE)
  km8 <- summary(survival::survfit(survival::Surv(time, status) ~ 1, data = as.data.frame(s8)), times = 2)$surv
  expect_lt(abs(km8 - (1 + th * lam * 2)^(-1 / th)), 0.006)
  # combinations: covariates, censoring groups, informative censoring in a group, ties, several causes, dependent plus informative censoring
  s9 <- sim_surv(causes = ev, cluster = c(40, 5), covariates = list(g = sim_categorical(c("a", "b")), x = sim_normal()), frailty = list(variance = .5),
                 censoring = list(a = cens_informative(.2), b = list(cens_uniform(1, 5), cens_informative(.1, strength = .5))), censoring_strata = ~g,
                 round = list(digits = 1), tau = 6, seed = 1, rng = "core")
  expect_equal(nrow(s9@data), 200L); expect_true(any(duplicated(s9@data$time[s9@data$status > 0]))); expect_match(paste(capture.output(print(s9)), collapse = "
"), "^Simulated.*
?.*")
  s10 <- sim_surv(causes = list(ev, list(baseline = "weibull", rate = .1, shape = 1.5)), n = 300, covariates = list(x = sim_normal()),
                  frailty = list(variance = .5, dist = "lognormal"), censoring = list(cens_dependent(~x, .3, rate = .1), cens_informative(.1)), tau = 6, seed = 2, rng = "core")
  expect_equal(s10@settings$K, 2L); expect_false(grepl("independent censoring", capture.output(print(s10))[1L]))
  # messages
  expect_error(sim_surv(causes = ev, n = 10, frailty = list(variance = -1)), "positive number")
  expect_error(sim_surv(causes = ev, n = 10, frailty = list(variance = 1, dist = "weibull")), "gamma")
  expect_error(sim_surv(causes = ev, n = 10, frailty = list(variance = 1, level = "cluster")), "needs 'cluster'")
  expect_error(sim_surv(causes = ev, n = 10, frailty = list(variance = 1, foo = 1)), "unknown element")
  expect_error(sim_surv(causes = list(baseline = "lognormal", location = 1, shape = 1), n = 10, frailty = list(variance = 1), tau = 5), "proportional-hazards")
  expect_error(sim_surv(causes = ev, n = 10, censoring = cens_informative(1), tau = 5), "needs 'frailty'")
  expect_error(sim_surv(causes = list(ev, ev), n = 10, frailty = list(variance = 1, shared_across_causes = FALSE), censoring = cens_informative(1), tau = 5), "shared")
  expect_error(sim_surv(causes = ev, n = 10, cluster = c(2, 5), frailty = list(variance = 1), entry = cens_uniform(0, 1), covariates = list(x = sim_binary(.5))), "not offered with 'cluster'")
  expect_error(sim_surv(causes = ev, cluster = c(2, 5), n = 11, tau = 5), "differs from the number")
  expect_error(sim_surv(causes = ev, cluster = c(2.5, 5), tau = 5), "positive whole numbers")
  expect_error(sim_surv(causes = ev, n = 10, frailty = list(variance = 1, cor = .5), tau = 5), "shared_across_causes = FALSE")
  expect_error(sim_surv(causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -.5, tau = .15, link = "PH")), n = 10, frailty = list(variance = 1), tau = 5), "not offered with scale")
})

test_that("sim_surv(cure =): mixture and promotion-time cure models, truth, combinations, messages", {
  lat <- list(baseline = "weibull", rate = .2, shape = 1.4, formula = ~a, coef = .5)
  at <- data.frame(a = 0, z = c(0, 1))
  for (ty in c("mixture", "nonmixture")) {
    s <- sim_surv(n = 60000, covariates = list(a = sim_normal(), z = sim_binary(.4)), causes = lat, cure = list(type = ty, fraction = .3, formula = ~z, coef = -.8),
                  censoring = cens_administrative(1e6), seed = 11, rng = "core", truth_at = at, times = c(0, 1, 5, 30))
    d <- as.data.frame(s); tl <- s@truth$latent$event
    pi <- stats::plogis(stats::qlogis(.3) + c(0, -.8))
    expect_equal(s@truth$cure$fraction, pi, tolerance = 1e-12); expect_equal(s@truth$cure$type, ty)
    for (j in 1:2) {                                                   # cured fraction against the binomial law
      sel <- d$z == j - 1; expect_gt(stats::binom.test(sum(sel & is.infinite(tl)), sum(sel), pi[j])$p.value, 1e-4)
    }
    sv <- s@truth$survival; Su30 <- exp(-.2 * 30^1.4)
    expect_equal(unname(sv[, 1]), c(1, 1))
    expect_equal(unname(sv[, 4]), if (ty == "mixture") pi + (1 - pi) * Su30 else pi^(1 - Su30), tolerance = 1e-9)
    expect_equal(unname(s@truth$cif[, , 1L]), unname(1 - s@truth$survival), tolerance = 1e-12)
    ks <- suppressWarnings(stats::ks.test(tl[d$a > -.05 & d$a < .05 & d$z == 0 & is.finite(tl)], function(t) { u <- 1 - exp(-.2 * t^1.4); if (ty == "mixture") u else (1 - .3^u) / (1 - .3) }))
    expect_gt(ks$p.value, 1e-4)
    expect_match(paste(capture.output(print(s)), collapse = "\n"), "Cure model")
    expect_equal(sum(is.infinite(tl)), s@settings$cure$cured)
    expect_true(all(d$status[is.infinite(tl)] == 0L))
  }
  # reproducible, and the first subjects do not depend on n
  a1 <- sim_surv(n = 50, causes = lat, covariates = list(a = sim_normal()), cure = list(fraction = .4), tau = 10, seed = 3, rng = "core")
  a2 <- sim_surv(n = 80, causes = lat, covariates = list(a = sim_normal()), cure = list(fraction = .4), tau = 10, seed = 3, rng = "core")
  expect_equal(as.data.frame(a1)$time, as.data.frame(a2)$time[1:50])
  # no cure covariates: one cured fraction for everybody; strength of the fraction
  b <- sim_surv(n = 20000, causes = list(baseline = "exponential", rate = .5), cure = list(fraction = .25), tau = 40, seed = 1, rng = "core", truth = FALSE)
  expect_gt(stats::binom.test(sum(is.infinite(b@truth$latent$event)), 20000, .25)$p.value, 1e-4)
  # a recovered fit: cure() on the simulated data recovers the cured fraction and the latency coefficient
  r <- sim_surv(n = 6000, causes = lat, covariates = list(a = sim_normal(), z = sim_binary(.5)), cure = list(fraction = .3, formula = ~z, coef = -.8), censoring = cens_administrative(25), seed = 5, rng = "core", truth = FALSE)
  f <- cure(Event(time, status) ~ a, as.data.frame(r), cure = ~z); cf <- stats::coef(f)
  expect_lt(abs(cf[["a"]] - .5), .12); expect_lt(abs(cf[["cure: (Intercept)"]] - stats::qlogis(.3)), .25)
  # combinations: censoring groups, entry, ties, other baselines, clusters without frailty
  g <- sim_surv(n = 500, causes = list(baseline = "lognormal", location = 1, shape = .8, formula = ~a, coef = .3), covariates = list(a = sim_normal(), g = sim_categorical(c("u", "v"))),
                cure = list(fraction = .3), censoring = list(u = cens_exponential(.05), v = cens_uniform(2, 30)), censoring_strata = ~g, round = list(digits = 1), seed = 2, rng = "core")
  expect_equal(nrow(g@data), 500L)
  e <- sim_surv(n = 300, causes = lat, covariates = list(a = sim_normal()), cure = list(fraction = .3), entry = cens_uniform(0, 2), censoring = cens_administrative(20), seed = 4, rng = "core", truth = FALSE)
  expect_equal(nrow(e@data), 300L); expect_true(all(e@data$time > e@data$entry))
  cl <- sim_surv(causes = lat, covariates = list(a = sim_normal()), cluster = c(20, 5), cure = list(fraction = .3), censoring = cens_administrative(20), seed = 6, rng = "core")
  expect_equal(nrow(cl@data), 100L)
  for (b2 in list(list(baseline = "gompertz", rate = .1, shape = .2), list(baseline = "loglogistic", location = 1, shape = .6), list(baseline = "pwexp", cuts = 2, rates = c(.1, .3)),
                  list(baseline = "gengamma", location = 1, shape = .9, Q = .5)))
    expect_equal(nrow(sim_surv(n = 50, causes = b2, cure = list(type = "nonmixture", fraction = .4), tau = 30, seed = 1, rng = "core", truth = FALSE)@data), 50L)
  # cured subjects never fail: no censoring and no tau is an error that says so
  expect_error(sim_surv(n = 20, causes = lat, covariates = list(a = sim_normal()), cure = list(fraction = .5), seed = 1, rng = "core"), "cured")
  # messages
  ev <- list(baseline = "exponential", rate = .3)
  expect_error(sim_surv(n = 10, causes = ev, cure = 1, tau = 5), "must be a list")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(foo = 1, fraction = .5), tau = 5), "unknown element")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(type = "weibull", fraction = .5), tau = 5), "mixture")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(), tau = 5), "fraction")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(fraction = 1), tau = 5), "fraction")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(fraction = c(.2, .3)), tau = 5), "fraction")
  expect_error(sim_surv(n = 10, causes = list(ev, ev), cure = list(fraction = .5), tau = 5), "exactly one cause")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(fraction = .5), frailty = list(variance = 1), tau = 5), "frailty")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(fraction = .5, formula = ~z, coef = 1), tau = 5), "needs 'data'")
  expect_error(sim_surv(n = 10, causes = ev, covariates = list(z = sim_binary(.5)), cure = list(fraction = .5, formula = ~z, coef = c(1, 2)), tau = 5), "needs 1 values")
  expect_error(sim_surv(n = 10, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -.5, tau = .15, link = "PH")), cure = list(fraction = .5), tau = 5), "not offered with scale")
})

test_that("sim_surv(target =): censoring proportion and shares of the causes are solved; summary tables; messages", {
  causes <- list(death = list(baseline = "weibull", rate = .2, shape = 1.5, formula = ~x, coef = .5), relapse = list(baseline = "exponential", rate = .1))
  s <- sim_surv(n = 100000, covariates = list(x = sim_binary(.5)), causes = causes, target = list(censored = .3, events = c(relapse = 1, death = 2)), seed = 1, rng = "core", truth = FALSE)
  d <- as.data.frame(s); tg <- s@settings$target
  expect_lt(abs(mean(d$status == 0) - .3), .008); expect_lt(abs(sum(d$status == 1) / sum(d$status > 0) - 2 / 3), .008)
  expect_equal(unname(tg$population[1L]), .3, tolerance = 1e-6)
  expect_equal(tg$multipliers[["death"]], 1); expect_equal(tg$causes$relapse$rate, .1 * tg$multipliers[["relapse"]])
  expect_equal(tg$causes$death$coef, .5)                                   # coefficients unchanged
  # reproducible
  s2 <- sim_surv(n = 100000, covariates = list(x = sim_binary(.5)), causes = causes, target = list(censored = .3, events = c(relapse = 1, death = 2)), seed = 1, rng = "core", truth = FALSE)
  expect_identical(as.data.frame(s2)$time, d$time)
  # an exact check without covariates: exponential event rate l, exponential censoring rate m, P(censored) = m / (l + m)
  e <- sim_surv(n = 10, causes = list(baseline = "exponential", rate = .5), target = list(censored = .25), seed = 3, rng = "core", truth = FALSE)
  expect_lt(abs(e@settings$target$censoring$rate - .5 / 3), .004)
  # uniform, Weibull and covariate-dependent censoring, AFT cause, cure, frailty, subdistribution, data
  chk <- function(s, p) expect_lt(abs(mean(s@data$status == 0) - p), .012)
  chk(sim_surv(n = 40000, causes = list(baseline = "lognormal", location = 1, shape = .8), censoring = cens_uniform(0, 5), target = list(censored = .4), seed = 2, rng = "core", truth = FALSE), .4)
  chk(sim_surv(n = 40000, causes = list(baseline = "exponential", rate = .3), censoring = cens_weibull(2, 3), target = list(censored = .55), seed = 2, rng = "core", truth = FALSE), .55)
  chk(sim_surv(n = 40000, causes = list(baseline = "exponential", rate = .3), covariates = list(x = sim_normal()), censoring = cens_dependent(~x, .5, rate = .1), target = list(censored = .35), seed = 2, rng = "core", truth = FALSE), .35)
  chk(sim_surv(n = 40000, causes = list(baseline = "exponential", rate = .3), cure = list(fraction = .3), target = list(censored = .5), seed = 2, rng = "core", truth = FALSE), .5)
  chk(sim_surv(n = 40000, causes = list(baseline = "exponential", rate = .3), frailty = list(variance = .8), censoring = cens_informative(1), target = list(censored = .3), seed = 2, rng = "core", truth = FALSE), .3)
  chk(sim_surv(n = 40000, causes = list(a = list(scale = "subdistribution", plateau = .5, baseline = "exponential", rate = 1), b = list(baseline = "exponential", rate = 1)), target = list(censored = .2), seed = 2, rng = "core", truth = FALSE), .2)
  chk(sim_surv(causes = list(baseline = "exponential", rate = .3, formula = ~x, coef = .2), data = data.frame(x = rep(0:1, 20000)), target = list(censored = .45), tau = 20, seed = 2, rng = "core", truth = FALSE), .45)
  # events only: shares under the given censoring
  v <- sim_surv(n = 60000, causes = list(a = list(baseline = "exponential", rate = .2), b = list(baseline = "weibull", rate = .2, shape = 1.4), c = list(baseline = "gompertz", rate = .1, shape = .1)),
                censoring = cens_exponential(.1), target = list(events = c(1, 1, 2)), tau = 10, seed = 5, rng = "core", truth = FALSE)
  sh <- tabulate(v@data$status[v@data$status > 0], 3L); expect_lt(max(abs(sh / sum(sh) - c(.25, .25, .5))), .01)
  expect_equal(v@settings$target$censoring, NULL)
  # print and summary
  out <- paste(capture.output(summary(sim_surv(n = 500, covariates = list(x = sim_binary(.5)), causes = causes, target = list(censored = .3, events = c(2, 1)), seed = 1, rng = "core"))), collapse = "\n")
  expect_match(out, "Target: censored 30%"); expect_match(out, "hazard multipliers"); expect_match(out, "population sample"); expect_match(out, "Cumulative incidence")
  # messages
  ev <- list(baseline = "exponential", rate = .3)
  expect_error(sim_surv(n = 10, causes = ev, target = .3), "'target' must be a list")
  expect_error(sim_surv(n = 10, causes = ev, target = list(censored = 1.2)), "in \\(0, 1\\)")
  expect_error(sim_surv(n = 10, causes = ev, target = list(events = c(1, 2))), "one cause")
  expect_error(sim_surv(n = 10, causes = list(ev, ev), target = list(events = 1)), "one positive share per cause")
  expect_error(sim_surv(n = 10, causes = list(a = ev, b = ev), target = list(events = c(x = 1, y = 2))), "must be the causes")
  expect_error(sim_surv(n = 10, causes = list(ev, list(baseline = "lognormal", location = 1, shape = 1)), target = list(events = c(1, 1))), "proportional-hazards")
  expect_error(sim_surv(n = 10, causes = ev, tau = 0.5, target = list(censored = .2), seed = 1, rng = "core"), "cannot be reached")
  expect_error(sim_surv(n = 10, causes = ev, cure = list(fraction = .4), target = list(censored = .2), seed = 1, rng = "core"), "cannot be reached")
  expect_error(sim_surv(n = 10, causes = ev, censoring = list(cens_exponential(1), cens_uniform(0, 1)), target = list(censored = .2)), "one random censoring mechanism")
  expect_error(sim_surv(n = 10, causes = ev, censoring = function(n) rexp(n), target = list(censored = .2)), "censoring function")
  expect_error(sim_surv(n = 10, causes = ev, covariates = list(x = sim_normal()), entry = cens_uniform(0, 1), target = list(censored = .2)), "not offered with 'entry'")
  expect_error(sim_surv(n = 10, causes = ev, data = data.frame(g = rep(1:2, 5)), censoring = list(`1` = NULL), censoring_strata = ~g, target = list(censored = .2)), "censoring_strata")
})

test_that("summary() shows the cumulative incidence of the whole population when the covariates are continuous", {
  skip_on_cran()
  # exponential causes: the conditional cumulative incidence is closed form, the population value is its mean over the covariate rows
  cz <- list(a = list(baseline = "exponential", rate = 0.2, formula = ~ x, coef = 0.5), b = list(baseline = "exponential", rate = 0.1, formula = ~ x, coef = -0.3))
  s <- sim_surv(n = 3000, causes = cz, covariates = list(x = sim_normal()), censoring = cens_exponential(0.1), seed = 1, rng = "core")
  pop <- s@truth$population; expect_equal(pop$rows, 3000)
  x <- s@data$x; h1 <- 0.2 * exp(0.5 * x); h2 <- 0.1 * exp(-0.3 * x)
  exact <- cbind(vapply(pop$times, function(t) mean(h1 / (h1 + h2) * -expm1(-(h1 + h2) * t)), 0), vapply(pop$times, function(t) mean(h2 / (h1 + h2) * -expm1(-(h1 + h2) * t)), 0))
  expect_lt(max(abs(SurvX:::.sim_population_cif(pop) - exact)), 1e-10)
  tab <- SurvX:::.sim_pop_table(s)
  expect_lt(max(abs(tab$truth - tab$sample)), 0.05)
  expect_output(summary(s), "whole population: truth averaged over 3000 covariate rows")
  # more than 20000 rows: equally spaced rows are used
  s2 <- sim_surv(n = 50000, causes = cz, covariates = list(x = sim_normal()), seed = 2, rng = "core")
  expect_equal(s2@truth$population$rows, 20000)
  # not needed when every row of the truth is matched by the data
  s3 <- sim_surv(n = 500, causes = cz, covariates = list(x = sim_binary(0.5)), seed = 3, rng = "core")
  expect_null(s3@truth$population)
  expect_false(any(grepl("whole population", capture.output(summary(s3)))))
  # frailty: marginal over the frailties drawn (gamma, closed form of the marginal survival function)
  s4 <- sim_surv(n = 20000, causes = list(baseline = "exponential", rate = 0.3), frailty = list(variance = 0.8), tau = 6, seed = 4, rng = "core")
  p4 <- s4@truth$population
  expect_lt(max(abs(SurvX:::.sim_population_cif(p4)[, 1] - (1 - (1 + 0.8 * 0.3 * p4$times)^(-1 / 0.8)))), 0.008)
  expect_output(summary(s4), "and their frailties")
  # cure, subdistribution, cumulative incidence and delayed entry
  cure <- sim_surv(n = 4000, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2, formula = ~ x, coef = 0.7), covariates = list(x = sim_normal()),
                   cure = list(fraction = 0.3, formula = ~ x, coef = 0.5), censoring = cens_uniform(0, 20), seed = 5, rng = "core")
  sd <- sim_surv(n = 4000, causes = list(a = list(scale = "subdistribution", plateau = 0.5, baseline = "exponential", rate = 1, formula = ~ x, coef = 0.5),
                                         b = list(baseline = "exponential", rate = 1)), covariates = list(x = sim_normal()), censoring = cens_exponential(0.3), seed = 6, rng = "core")
  cif <- sim_surv(n = 4000, causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15, link = "PH", formula = ~ x, coef = 0.5),
                                          b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.1, link = "PO", formula = ~ x, coef = -0.4)),
                  covariates = list(x = sim_uniform(-1, 1)), censoring = cens_exponential(0.05), tau = 15, seed = 7, rng = "core")
  ent <- sim_surv(n = 4000, causes = cz, covariates = list(x = sim_normal()), entry = cens_exponential(0.5), censoring = cens_exponential(0.1), seed = 8, rng = "core")
  expect_equal(ent@truth$population$rows, 20000)
  for (obj in list(cure, sd, cif, ent)) { tb <- SurvX:::.sim_pop_table(obj); expect_false(anyNA(tb$truth)); expect_lt(max(abs(tb$truth - tb$sample), na.rm = TRUE), 0.06) }
})

test_that("the first subjects of delayed-entry data do not depend on n; print, cure count and plot()", {
  cs <- list(baseline = "weibull", rate = 0.15, shape = 1.3, formula = ~ x, coef = 0.5)
  g <- function(n, rg, ...) as.data.frame(sim_surv(n = n, covariates = list(x = sim_binary(0.5)), causes = cs, entry = cens_uniform(0, 6),
                                                    censoring = cens_exponential(0.05), seed = 11, rng = rg, truth = FALSE, ...))
  for (rg in c("core", "R")) {
    big <- g(5000, rg)
    for (m in c(1, 50, 900, 1700)) expect_equal(g(m, rg), big[seq_len(m), ], ignore_attr = TRUE)
    h <- function(n) as.data.frame(sim_surv(n = n, covariates = list(x = sim_binary(0.5)), causes = cs, entry = cens_uniform(0, 6),
                                            censoring_strata = ~ x, censoring = list("0" = cens_exponential(0.05), "1" = cens_uniform(2, 20)),
                                            round = list(step = 0.5), cure = list(fraction = 0.2), seed = 12, rng = rg, truth = FALSE))
    expect_equal(h(40), h(1500)[1:40, ], ignore_attr = TRUE)
  }
  s <- sim_surv(n = 3000, covariates = list(x = sim_binary(0.5)), causes = cs, entry = cens_uniform(0, 6), cure = list(fraction = 0.3),
                censoring = cens_administrative(20), seed = 2, rng = "core")
  expect_identical(s@settings$cure$cured, sum(is.infinite(s@truth$latent$event)))
  expect_identical(nrow(s@truth$latent), 3000L)
  out <- utils::capture.output(print(sim_surv(n = 10, causes = cs[1:3], censoring = cens_administrative(5), seed = 1, rng = "core")))
  expect_match(out[1L], "no random censoring, administrative censoring at 5", fixed = TRUE)
  expect_false(any(grepl("()", out, fixed = TRUE)))
  expect_error(plot(s), "plot\\(\\) is not defined for the result of sim_surv")
})

test_that("time-varying effects: truth and data agree with closed forms (SIM3, slice 1)", {
  tm <- c(0, 1e-12, 0.01, 0.5, 1, 2, 3.5, 5)
  f <- function(cz, n = 4000) sim_surv(causes = cz, data = data.frame(z = rep(1, n)), times = tm, tmax = 5, tau = 5, truth_at = data.frame(z = 1), seed = 21, rng = "core")
  chk <- function(s, H) {
    expect_equal(s@truth$survival[1L, ], exp(-H(tm)), tolerance = 1e-10)
    expect_equal(s@truth$cif[1L, , 1L], -expm1(-H(tm)), tolerance = 1e-10)
    expect_equal(s@truth$rmst, integrate(function(u) exp(-H(u)), 0, 5, rel.tol = 1e-11, subdivisions = 1000)$value, tolerance = 1e-8)
    t0 <- s@truth$latent$event; t0 <- t0[t0 <= 5]
    expect_gt(suppressWarnings(ks.test(-expm1(-H(t0)) / -expm1(-H(5)), "punif"))$p.value, 0.001)
  }
  # linear in t on an exponential baseline is a Gompertz model; log t on a Weibull baseline is a Weibull model; steps give a piecewise exponential
  chk(f(list(baseline = "exponential", rate = 0.3, tt = list(formula = ~ z, g = "linear", coef = 0.4))), function(t) 0.3 / 0.4 * expm1(0.4 * t))
  chk(f(list(baseline = "exponential", rate = 0.5, tt = list(formula = ~ z, g = "linear", coef = -0.2))), function(t) -0.5 / 0.2 * expm1(-0.2 * t))
  chk(f(list(baseline = "weibull", rate = 0.3, shape = 1.5, tt = list(formula = ~ z, g = "log", coef = -0.6))), function(t) 0.3 * 1.5 * t^0.9 / 0.9)
  chk(f(list(baseline = "weibull", rate = 0.3, shape = 0.5, tt = list(formula = ~ z, g = "log", coef = -0.4))), function(t) 0.3 * 0.5 * t^0.1 / 0.1)
  chk(f(list(baseline = "exponential", rate = 0.2, tt = list(formula = ~ z, g = "step", cuts = c(1, 2), coef = c(1, -1)))),
      function(t) 0.2 * (pmin(t, 1) + exp(1) * pmax(pmin(t, 2) - 1, 0) + exp(-1) * pmax(t - 2, 0)))
})

test_that("time-varying effects with competing causes: truth, data, reproducibility and the other options", {
  tm <- c(0.5, 1, 2, 3.5, 5)
  cz <- list(a = list(baseline = "weibull", rate = 0.2, shape = 1.3, tt = list(list(formula = ~ z, g = "linear", coef = 0.3), list(formula = ~ z, g = "step", cuts = 1.5, coef = 0.7))),
             b = list(baseline = "pwexp", cuts = c(1, 3), rates = c(0.1, 0.3, 0.2)))
  s <- sim_surv(causes = cz, data = data.frame(z = rep(1, 20000)), times = tm, tau = 5, truth_at = data.frame(z = 1), seed = 5, rng = "core")
  h <- list(function(u) 0.2 * 1.3 * u^0.3 * exp(0.3 * u + 0.7 * (u > 1.5)), function(u) c(0.1, 0.3, 0.2)[findInterval(u, c(1, 3), left.open = TRUE) + 1])
  integ <- function(f, t) { b <- c(c(0, 1, 1.5, 3)[c(0, 1, 1.5, 3) < t], t); sum(mapply(function(l, r) integrate(f, l, r, rel.tol = 1e-11, subdivisions = 1000)$value, head(b, -1L), b[-1L])) }
  H <- function(u) vapply(u, function(v) if (v <= 0) 0 else integ(h[[1L]], v) + integ(h[[2L]], v), 0)
  for (k in 1:2) expect_equal(s@truth$cif[1L, , k], vapply(tm, function(t) integ(function(u) h[[k]](u) * exp(-H(u)), t), 0), tolerance = 1e-8)
  est <- predict(aj(Event(time, status) ~ 1, as.data.frame(s)), times = tm[-5L])
  expect_lt(max(abs(c(est$cif.1, est$cif.2) - c(s@truth$cif[1L, -5L, ]))), 0.015)
  expect_match(utils::capture.output(print(s))[3L], "Time-varying effects on the hazard: z x t (cause 'a'), z x I(t > 1.5) (cause 'a')", fixed = TRUE)
  # a coefficient of zero gives the data of the generator without time-varying effects (same random numbers for a piecewise baseline)
  g <- function(...) as.data.frame(sim_surv(500, causes = list(baseline = "pwexp", cuts = 1, rates = c(0.3, 0.5), ...), covariates = list(z = sim_binary(0.5)), seed = 3, rng = "core", truth = FALSE))
  expect_equal(g(tt = list(formula = ~ z, g = "linear", coef = 0)), g(), tolerance = 1e-10)
  # the first subjects do not depend on n; both generators of random numbers
  w <- list(baseline = "weibull", rate = 0.3, shape = 1.2, formula = ~ z, coef = 0.5, tt = list(formula = ~ z, g = "log", coef = -0.3))
  for (rg in c("core", "R")) {
    d <- function(n) as.data.frame(sim_surv(n, causes = w, covariates = list(z = sim_binary(0.5)), censoring = cens_exponential(0.1), seed = 9, rng = rg, truth = FALSE))
    expect_equal(d(50), d(400)[1:50, ], ignore_attr = TRUE)
  }
  # frailty, clusters, parametric censoring model, ties; delayed entry; censoring groups; target
  x <- sim_surv(causes = w, covariates = list(z = sim_binary(0.5)), cluster = c(100, 5), frailty = list(variance = 0.5), censoring = list(baseline = "exponential", rate = 0.1), tau = 6, round = list(step = 0.1), seed = 2, rng = "core")
  expect_identical(nrow(as.data.frame(x)), 500L); expect_true(any(as.data.frame(x)$status == 0L))
  expect_false(anyNA(SurvX:::.sim_pop_table(x)$truth))
  e <- sim_surv(400, causes = w, covariates = list(z = sim_binary(0.5)), entry = cens_uniform(0, 1), censoring = cens_exponential(0.1), seed = 2, rng = "core")
  expect_true(all(as.data.frame(e)$time > as.data.frame(e)$entry))
  expect_false(anyNA(SurvX:::.sim_pop_table(e)$truth))
  gr <- sim_surv(500, causes = w, covariates = list(z = sim_binary(0.5)), censoring_strata = ~ z, censoring = list("0" = cens_exponential(0.1), "1" = NULL), tau = 8, seed = 2, rng = "core")
  expect_true(all(as.data.frame(gr)$time[as.data.frame(gr)$z == 1 & as.data.frame(gr)$status == 0L] == 8))
  tg <- sim_surv(20000, causes = list(a = w, b = list(baseline = "exponential", rate = 0.2)), covariates = list(z = sim_binary(0.5)), target = list(censored = 0.3, events = c(2, 1)), tau = 8, seed = 2, rng = "core", truth = FALSE)
  st <- as.data.frame(tg)$status
  expect_equal(mean(st == 0L), 0.3, tolerance = 0.05); expect_equal(sum(st == 1L) / sum(st > 0L), 2 / 3, tolerance = 0.03)
})

test_that("time-varying effects: refused specifications", {
  cv <- list(z = sim_binary(0.5))
  g <- function(tt, ...) sim_surv(50, causes = c(list(baseline = "weibull", rate = 0.3, shape = 1, tt = tt), list(...)), covariates = cv, seed = 1, rng = "core")
  expect_error(g(list(formula = ~ z, g = "log", coef = -1.5)), "infinite at every positive time")
  expect_error(g(list(formula = ~ z, g = "square", coef = 1)), "'g' must be")
  expect_error(g(list(formula = ~ z, g = "step", coef = 1)), "'cuts' must be increasing positive times")
  expect_error(g(list(formula = ~ z, g = "step", cuts = c(1, 2), coef = 1)), "1 x 2 matrix")
  expect_error(g(list(formula = ~ z, g = "linear", coef = c(1, 2))), "'coef' needs 1 values")
  expect_error(g(list(formula = ~ z, g = "linear", coef = 1, cuts = 1)), "'cuts' belongs to")
  expect_error(g(list(z = 1)), "formula, g, coef")
  expect_error(g(list(formula = ~ z, g = "linear", coef = 1), scale = "AFT", location = 0), "proportional-hazards")
  tv <- list(formula = ~ z, g = "linear", coef = 1)
  expect_error(sim_surv(50, causes = list(baseline = "exponential", rate = 1, tt = tv), covariates = cv, cure = list(fraction = 0.3)), "not offered with 'cure'")
  expect_error(sim_surv(50, causes = list(list(scale = "cif", baseline = "gompertz", rho = -1, tau = 0.3, tt = tv)), covariates = cv), "not offered with scale")
  expect_error(sim_surv(50, causes = list(list(scale = "subdistribution", plateau = 0.5, baseline = "exponential", rate = 1), list(baseline = "exponential", rate = 1, tt = tv)), covariates = cv), "belongs to the first cause")
  expect_error(sim_surv(50, causes = list(baseline = "exponential", rate = 1), censoring = list(baseline = "exponential", rate = 1, tt = tv), covariates = cv), "unknown element")
  expect_error(cens_dependent(~ z, 1, rate = 1, tt = tv) |> (\(m) sim_surv(50, causes = list(baseline = "exponential", rate = 1), censoring = m, covariates = cv))(), "unknown element")
})

test_that("time-varying effects on the subdistribution hazard: truth against numerical integration, data, refusals", {
  x <- data.frame(z = rep(0:1, 4000))
  cz <- function(tt = NULL, shape = 1) list(a = c(list(scale = "subdistribution", plateau = 0.6, baseline = "weibull", rate = 1, shape = shape, formula = ~ z, coef = 0.5), if (!is.null(tt)) list(tt = tt)),
                                            b = list(baseline = "exponential", rate = 0.5))
  tm <- c(0, 0.3, 1, 2, 5)
  a <- sim_surv(data = x, causes = cz(), tau = 5, times = tm, seed = 1, rng = "core")@truth
  b <- sim_surv(data = x, causes = cz(list(formula = ~ z, g = "linear", coef = 0)), tau = 5, times = tm, seed = 1, rng = "core")@truth
  expect_equal(b$cif, a$cif, tolerance = 1e-12); expect_equal(b$survival, a$survival, tolerance = 1e-12); expect_equal(b$rmst, a$rmst, tolerance = 1e-10)
  forms <- list(list(formula = ~ z, g = "linear", coef = -0.4), list(formula = ~ z, g = "log", coef = 0.5), list(formula = ~ z, g = "step", cuts = 1, coef = 0.9))
  for (tt in forms) {
    s <- sim_surv(data = x, causes = cz(tt), tau = 5, times = tm, seed = 2, rng = "core")
    g <- switch(tt$g, linear = function(t) t, log = log, step = function(t) as.numeric(t > 1))
    lam <- function(t) 0.6 * exp(-t) / (0.4 + 0.6 * exp(-t)) * exp(0.5 + tt$coef * g(t))
    integ <- function(l, u) integrate(lam, l, u, rel.tol = 1e-11, subdivisions = 1000)$value
    Lam <- function(t) if (t <= 0) 0 else if (t <= 1) integ(0, t) else integ(0, 1) + integ(1, t)
    F1 <- vapply(tm, function(t) -expm1(-Lam(t)), 0)
    F2 <- exp(-(integ(0, 1) + integ(1, Inf))) * -expm1(-0.5 * tm)
    r <- which(s@truth$at$z == 1)
    expect_equal(s@truth$cif[r, , 1L], F1, tolerance = 1e-8)
    expect_equal(s@truth$cif[r, , 2L], F2, tolerance = 1e-8)
    S <- Vectorize(function(t) exp(-Lam(t)) - exp(-(integ(0, 1) + integ(1, Inf))) * -expm1(-0.5 * t))
    expect_equal(s@truth$rmst[r], integrate(S, 0, 1, rel.tol = 1e-10)$value + integrate(S, 1, 5, rel.tol = 1e-10)$value, tolerance = 1e-8)
    d <- as.data.frame(s); d <- d[d$z == 1, ]
    for (k in 1:2) expect_lt(max(abs(vapply(tm[2:4], function(t) mean(d$status == k & d$time <= t), 0) - s@truth$cif[r, 2:4, k])), 0.03)
  }
  # the first subjects do not depend on n; censoring, ties, entry, target and the population table
  tt <- forms[[2L]]
  f <- function(n, ...) sim_surv(n, causes = cz(tt), covariates = list(z = sim_binary(0.5)), seed = 4, rng = "core", ...)
  expect_equal(as.data.frame(f(50, tau = 5, truth = FALSE)), as.data.frame(f(400, tau = 5, truth = FALSE))[1:50, ], ignore_attr = TRUE)
  w <- f(500, tau = 4, censoring = list(baseline = "exponential", rate = 0.2), round = list(step = 0.1))
  expect_true(any(as.data.frame(w)$status == 0L)); expect_false(anyNA(SurvX:::.sim_pop_table(w)$truth))
  e <- f(300, tau = 4, entry = cens_uniform(0, 0.5))
  expect_true(all(as.data.frame(e)$time > as.data.frame(e)$entry))
  expect_equal(mean(as.data.frame(f(20000, tau = 4, target = list(censored = 0.3), truth = FALSE))$status == 0L), 0.3, tolerance = 0.05)
  expect_match(utils::capture.output(print(w))[3L], "Time-varying effects on the hazard: z x log(t) (cause 'a')", fixed = TRUE)
  # a positive linear effect brings the incidence of the first cause to 1
  u <- sim_surv(data = x, causes = cz(list(formula = ~ z, g = "linear", coef = 3)), tau = 50, times = c(10, 50), seed = 5, rng = "core")
  expect_equal(u@truth$cif[u@truth$at$z == 1, , 1L], c(1, 1)); expect_false(anyNA(u@truth$rmst))
  expect_error(sim_surv(data = x, causes = cz(list(formula = ~ z, g = "log", coef = -1.5)), tau = 5), "infinite at every positive time")
})

test_that("time-varying effects of spline baselines of the cumulative incidence (as directcif(tvc = ))", {
  kn <- c(-3, -0.8, log(2))
  cz <- list(a = list(scale = "cif", baseline = "spline", knots = kn, theta = c(-3.5, 2.2, 0.1), formula = ~ z, coef = 0.4, tvc = list(formula = ~ z, coef = c(0.5, 0.05))),
             b = list(scale = "cif", baseline = "spline", knots = kn, theta = c(-4, 2, 0), formula = ~ z, coef = -0.3))
  x <- data.frame(z = rep(0:1, 5000)); tm <- c(0.3, 1, 2)
  s <- sim_surv(data = x, causes = cz, tau = 2, times = tm, seed = 3, rng = "core")
  rcs <- function(t, g) { xx <- (log(t) - kn[1]) / (kn[3] - kn[1]); k <- (kn[2] - kn[1]) / (kn[3] - kn[1]); p3 <- function(a) pmax(a, 0)^3
    g[1] + g[2] * xx + g[3] * (p3(xx - k) - (1 - k) * p3(xx) - k * p3(xx - 1)) }
  for (z in 0:1) {
    r <- which(s@truth$at$z == z)
    Fa <- -expm1(-exp(rcs(tm, c(-3.5, 2.2 + 0.5 * z, 0.1 + 0.05 * z)) + 0.4 * z)); Fb <- -expm1(-exp(rcs(tm, c(-4, 2, 0)) - 0.3 * z))
    expect_equal(s@truth$cif[r, , 1L], Fa, tolerance = 1e-12); expect_equal(s@truth$cif[r, , 2L], Fb, tolerance = 1e-12)
    d <- as.data.frame(s); d <- d[d$z == z, ]
    expect_lt(max(abs(c(vapply(tm, function(t) mean(d$status == 1 & d$time <= t), 0) - Fa, vapply(tm, function(t) mean(d$status == 2 & d$time <= t), 0) - Fb))), 0.025)
  }
  expect_true(all(is.na(s@truth$plateau)))
  expect_false(anyNA(SurvX:::.sim_pop_table(sim_surv(300, causes = cz, covariates = list(z = sim_normal(0, 0.3)), tau = 2, seed = 7, rng = "core"))$truth))
  expect_match(utils::capture.output(print(s))[3L], "Time-varying effects: z x spline of log t (cause 'a')", fixed = TRUE)
  # one cause: the incidence tends to 1 and no study end is needed
  one <- sim_surv(data = x, causes = cz["a"], times = tm, seed = 3, rng = "core")
  expect_equal(one@truth$cif[, , 1L], s@truth$cif[, , 1L], tolerance = 1e-12); expect_equal(unname(one@truth$plateau[, 1L]), c(1, 1))
  g <- function(causes, ...) sim_surv(data = x, causes = causes, seed = 1, rng = "core", ...)
  expect_error(g(cz), "give 'tau'")
  expect_error(g(cz, tau = 50), "add up to more than 1")
  expect_error(g(cz, tau = 2, times = c(1, 3)), "must not exceed it")
  b <- cz; b$a$tvc$coef <- c(-5, 0); expect_error(g(b, tau = 2), "row 2 .z = 1. the spline log u\\(t\\) does not increase|does not increase")
  b <- cz; b$a$theta <- c(-3.5, -1, 0); expect_error(g(b, tau = 2), "does not increase")
  b <- cz; b$a$tvc$coef <- 1; expect_error(g(b, tau = 2), "1 x 2 matrix")
  b <- cz; b$a$coeff <- 1; expect_error(g(b, tau = 2), "unknown element")
  b <- cz; b$a$tt <- list(formula = ~ z, g = "log", coef = 1); expect_error(g(b, tau = 2), "use 'tvc'")
  b <- list(list(scale = "cif", baseline = "gompertz", rho = -1, tau = 0.3, tvc = list(formula = ~ z, coef = 1)))
  expect_error(g(b, tau = 2), "needs baseline = \"spline\"")
})

test_that("interval censoring: intervals follow from the latent times and the examinations", {
  vis <- c(1, 2, 3.5, 5)
  d <- sim_surv(n = 400, causes = list(a = list(baseline = "weibull", rate = 0.15, shape = 1.3), b = list(baseline = "exponential", rate = 0.1)),
                censoring = cens_exponential(0.05), tau = 4, interval = list(visits = vis), seed = 3, rng = "core")
  x <- as.data.frame(d)
  expect_named(x, c("left", "right", "status"))
  T <- d@truth$latent$event; C <- pmin(d@truth$latent$censoring, 4)
  L <- numeric(400); R <- rep(Inf, 400)
  for (v in vis) { at <- v <= C; L[at & v < T] <- v; R[at & v >= T & !is.finite(R)] <- v }
  expect_identical(x$left, L); expect_identical(x$right, R)
  expect_identical(x$status > 0L, is.finite(R))
  plain <- sim_surv(n = 400, causes = list(a = list(baseline = "weibull", rate = 0.15, shape = 1.3), b = list(baseline = "exponential", rate = 0.1)),
                    censoring = cens_exponential(0.05), tau = 4, seed = 3, rng = "core")
  expect_identical(d@truth$latent, plain@truth$latent)
  expect_identical(d@truth$cif, plain@truth$cif)
  expect_identical(x$status[x$status > 0L], plain@data$status[x$status > 0L])
  iv <- d@settings$interval
  expect_equal(iv$between + iv$left_censored + iv$right_censored, 400)
})

test_that("interval censoring: first subjects do not depend on n, missed and jittered examinations, no tau needed with cure", {
  f <- function(n, ...) as.data.frame(sim_surv(n = n, causes = list(baseline = "weibull", rate = 0.2, shape = 1.2), seed = 5, ...,
                                               interval = list(visits = 1:6, miss = 0.4, jitter = 0.3)))
  for (rng in c("core", "R")) expect_equal(f(50, rng = rng), f(200, rng = rng)[1:50, ], ignore_attr = TRUE)
  x <- f(200, rng = "core")
  expect_true(all(x$left < x$right))
  cu <- sim_surv(n = 100, causes = list(baseline = "weibull", rate = 0.2, shape = 1), cure = list(fraction = 0.5), interval = list(visits = 3), seed = 1)
  expect_true(all(cu@data$left %in% c(0, 3)))
  expect_output(print(cu), "current status")
  expect_output(summary(cu), "True cumulative incidence")
})

test_that("interval censoring works with the models of the package and refuses what has no meaning", {
  d <- sim_surv(n = 300, covariates = list(z = sim_binary(0.5)), causes = list(baseline = "weibull", rate = 0.2, shape = 1.3, formula = ~ z, coef = 0.5),
                interval = list(visits = seq(0.5, 6, 0.5), miss = 0.2), seed = 2, rng = "core")
  expect_true(all(is.finite(coef(parsurv(Interval(left, right) ~ z, d)))))
  expect_error(turnbull(Interval(left, right) ~ z, d, B = 0, test = FALSE), NA)
  expect_error(cox(Interval(left, right) ~ z, d), "interval-censored")
  w <- list(baseline = "weibull", rate = 0.2, shape = 1)
  bad <- function(..., msg) expect_error(sim_surv(n = 20, causes = w, seed = 1, ...), msg)
  bad(interval = list(visits = c(2, 1)), msg = "increasing positive")
  bad(interval = list(visits = 1, miss = 1), msg = "interval\\$miss")
  bad(interval = list(visits = 1, jitter = -1), msg = "interval\\$jitter")
  bad(interval = list(visit = 1), msg = "unknown element")
  bad(interval = 3, msg = "must be a list")
  bad(interval = list(visits = 1), round = list(digits = 1), msg = "not offered with 'round'")
  bad(interval = list(visits = 1), target = list(censored = 0.3), msg = "'target' is not offered")
  bad(interval = list(visits = 1), entry = cens_uniform(0, 1), msg = "not offered with 'entry'")
  bad(interval = list(visits = 1), covariates = list(left = sim_binary(0.5)), msg = "rename")
})

# ---- stage SIM3, slice 4: discrete time, treatment assignment and separable effects --------------------------------------------------------------

disc_causes <- list(y = list(scale = "discrete", breaks = 0:4, intercept = c(-1.5, -1.4, -1.3, -1.2), formula = ~ a, coef = -0.6),
                    d = list(scale = "discrete", intercept = -2, formula = ~ a, coef = 0.5))

test_that("discrete time: the truth is the product of the logistic hazards and the data follow it", {
  d <- sim_surv(n = 20000, causes = disc_causes, covariates = list(a = sim_binary(0.5)), seed = 4, rng = "core", truth_at = data.frame(a = 0:1))
  for (a in 0:1) {
    hy <- stats::plogis(c(-1.5, -1.4, -1.3, -1.2) - 0.6 * a); hd <- stats::plogis(rep(-2, 4) + 0.5 * a)
    S <- cumprod((1 - hd) * (1 - hy)); S0 <- c(1, S[-4])
    F1 <- cumsum(S0 * (1 - hd) * hy); F2 <- cumsum(S0 * hd)
    expect_equal(d@truth$cif[a + 1L, -1L, "y"], F1, tolerance = 1e-14)
    expect_equal(d@truth$cif[a + 1L, -1L, "d"], F2, tolerance = 1e-14)
    expect_equal(d@truth$survival[a + 1L, -1L], S, tolerance = 1e-14)
    x <- d@data[d@data$a == a, ]
    expect_equal(mean(x$status == 1L), F1[4], tolerance = 0.03)
    expect_equal(mean(x$status == 2L), F2[4], tolerance = 0.05)
  }
  expect_true(all(d@data$time %in% 1:4))
  expect_identical(d@truth$times, as.double(0:4))
  expect_output(print(d), "Discrete time: 4 intervals")
  expect_output(summary(d), "Aalen-Johansen")
  expect_equal(as.data.frame(sim_surv(n = 50, causes = disc_causes, covariates = list(a = sim_binary(0.5)), seed = 4, rng = "core")),
               as.data.frame(d)[1:50, ], ignore_attr = TRUE)
})

test_that("discrete time: censoring, tau and one coefficient set per interval", {
  cz <- list(list(scale = "discrete", breaks = c(0, 1, 3), intercept = -1, formula = ~ z, coef = matrix(c(0.5, -0.5), 1)),
             list(scale = "discrete", intercept = -2))
  d <- sim_surv(n = 2000, causes = cz, covariates = list(z = sim_binary(0.5)), censoring = cens_exponential(0.2), tau = 2, seed = 9, rng = "core",
                truth_at = data.frame(z = 1))
  expect_true(max(d@data$time) <= 2)
  expect_true(all(d@data$time[d@data$status > 0L] == 1))
  expect_identical(d@truth$tau_rmst, 2)
  h1 <- stats::plogis(c(-0.5, -1.5)); h2 <- stats::plogis(c(-2, -2))
  expect_equal(unname(d@truth$cif[1L, 2L, 1L]), (1 - h2[1]) * h1[1], tolerance = 1e-14)
  expect_equal(d@truth$rmst, 1 + (1 - h1[1]) * (1 - h2[1]), tolerance = 1e-14)
})

test_that("a binary covariate assigned by a logistic model of other covariates", {
  v <- list(a = sim_binary(0.4, ~ x, 0.8), x = sim_normal())
  d <- sim_surv(n = 40000, covariates = v, causes = list(baseline = "exponential", rate = 1), seed = 3, rng = "core", truth = FALSE)
  g <- stats::glm(a ~ x, stats::binomial(), d@data)
  expect_equal(unname(stats::coef(g)), c(stats::qlogis(0.4), 0.8), tolerance = 0.05)
  # the other covariates are not changed by it
  x <- sim_surv(n = 40000, covariates = v["x"], causes = list(baseline = "exponential", rate = 1), seed = 3, rng = "core", truth = FALSE)
  expect_identical(d@data$x, x@data$x)
  expect_error(sim_binary(0.5, ~ x), "coef")
  expect_error(sim_binary(0.5, coef = 1), "formula")
})

test_that("separable truth in continuous time agrees with numerical integration and with the conditional truth", {
  cz <- list(y = list(baseline = "weibull", rate = 0.15, shape = 1.3, formula = ~ a + x, coef = c(-0.5, 0.3)),
             d = list(baseline = "gompertz", rate = 0.08, shape = 0.1, formula = ~ a + x, coef = c(0.4, 0.2)))
  d <- sim_surv(n = 4, causes = cz, covariates = list(x = sim_normal(), a = sim_binary(0.5)), seed = 21, rng = "core",
                times = c(1, 5), separable = list(treatment = "a"), truth_at = data.frame(x = 0, a = 0))
  sp <- d@truth$separable
  expect_identical(sp$levels, c("0", "1"))
  expect_true(sp$identified)
  x <- d@data$x
  one <- function(t, ay, ad) mean(vapply(x, function(w) stats::integrate(function(s) {
    hy <- 0.15 * exp(-0.5 * ay + 0.3 * w); hd <- 0.08 * exp(0.4 * ad + 0.2 * w)
    exp(-hy * s^1.3 - hd * expm1(0.1 * s) / 0.1) * hy * 1.3 * s^0.3
  }, 0, t, rel.tol = 1e-12)$value, 0))
  for (i in seq_len(nrow(sp$risk))) expect_equal(sp$risk$risk[i], one(sp$risk$time[i], sp$risk$a_y[i], sp$risk$a_d[i]), tolerance = 1e-5)
  risk <- function(ay, ad) sp$risk$risk[sp$risk$a_y == ay & sp$risk$a_d == ad]
  total <- sp$effects[sp$effects$effect == "total", ]
  expect_equal(total$difference, risk(1, 1) - risk(0, 0), tolerance = 1e-14)
  expect_output(print(d), "Separable effects of a")
  expect_output(summary(d), "indirect")
})

test_that("separable truth: discrete time, time-varying effects, frailty and the options of the simulator", {
  d <- sim_surv(n = 100, causes = disc_causes, covariates = list(a = sim_binary(0.5)), seed = 2, rng = "core", separable = list(treatment = "a"))
  hy <- function(a) stats::plogis(c(-1.5, -1.4, -1.3, -1.2) - 0.6 * a); hd <- function(a) stats::plogis(rep(-2, 4) + 0.5 * a)
  for (ay in 0:1) for (ad in 0:1) {
    S <- cumprod((1 - hd(ad)) * (1 - hy(ay)))
    got <- d@truth$separable$risk
    expect_equal(got$risk[got$a_y == ay & got$a_d == ad & got$time > 0], cumsum(c(1, S[-4]) * (1 - hd(ad)) * hy(ay)), tolerance = 1e-14)
  }
  w <- function(...) list(baseline = "exponential", rate = 0.2, formula = ~ a, coef = 0.4, ...)
  run <- function(causes = list(w(), w()), ...) sim_surv(n = 60, causes = causes, covariates = list(a = sim_binary(0.5)), seed = 6, rng = "core",
                                                         times = c(1, 3), separable = list(treatment = "a"), ...)
  base <- run()@truth$separable$risk$risk
  # a time-varying effect with coefficient zero leaves the truth unchanged
  expect_equal(run(list(w(tt = list(formula = ~ a, g = "linear", coef = 0)), w()))@truth$separable$risk$risk, base, tolerance = 1e-10)
  expect_equal(run(censoring = cens_exponential(0.1))@truth$separable$risk$risk, base, tolerance = 1e-14)
  expect_equal(run(interval = list(visits = 1:4))@truth$separable$risk$risk, base, tolerance = 1e-14)
  expect_false(run(frailty = list(variance = 1))@truth$separable$identified)
  expect_true(run(frailty = list(variance = 1, shared_across_causes = FALSE))@truth$separable$identified)
  expect_output(print(run(frailty = list(variance = 1))), "not identified")
  expect_true(nrow(run(entry = cens_uniform(0, 1))@truth$separable$risk) > 0)
  expect_true(nrow(run(target = list(censored = 0.3))@truth$separable$risk) > 0)
  three <- run(list(w(), w(), w()))@truth$separable
  expect_identical(three$cause, "1")
  # the estimator of the package recovers the discrete truth
  d <- sim_surv(n = 20000, causes = disc_causes, covariates = list(a = sim_binary(0.5)), seed = 8, rng = "core", separable = list(treatment = "a"))
  fit <- separable_effects(Event(time, status) ~ a, d@data, treatment = "a", cause = 1, breaks = 0:4, B = 0)
  expect_s7_class(fit, SurvXSeparable)
})

test_that("discrete scale and separable refuse what has no meaning", {
  v <- list(a = sim_binary(0.5))
  bad <- function(causes = disc_causes, ..., msg) expect_error(sim_surv(n = 20, causes = causes, covariates = v, seed = 1, ...), msg)
  bad(disc_causes[1L], msg = "exactly two causes")
  bad(entry = cens_uniform(0, 1), msg = "'entry' is not offered")
  bad(round = list(digits = 1), msg = "'round' is not offered")
  bad(interval = list(visits = 1), msg = "'interval' is not offered")
  bad(cluster = c(5, 4), msg = "'cluster' is not offered")
  bad(frailty = list(variance = 1), msg = "'frailty' is not offered")
  bad(times = c(1, 9), msg = "must not exceed")
  z <- disc_causes; z$y$breaks <- c(1, 2)
  bad(z, msg = "start at 0")
  z <- disc_causes; z$y$intercept <- c(-1, -2)
  bad(z, msg = "'intercept'")
  z <- disc_causes; z$d$rate <- 1
  bad(z, msg = "unknown element")
  bad(separable = "a", msg = "must be a list")
  bad(separable = list(treatment = "b"), msg = "is not a covariate")
  bad(separable = list(treatment = "a", cause = 3), msg = "must be one of the causes")
  bad(separable = list(treatment = "a", cause = 2), msg = "the first cause")
  bad(separable = list(treatment = "a"), truth = FALSE, msg = "truth = FALSE")
  e <- list(baseline = "exponential", rate = 0.2)
  bad(e, separable = list(treatment = "a"), msg = "at least two causes")
  bad(list(list(scale = "subdistribution", plateau = 0.4, baseline = "exponential", rate = 1), e), separable = list(treatment = "a"), msg = "cause-specific")
  expect_error(sim_surv(n = 20, causes = list(e, e), covariates = list(a = sim_normal()), seed = 1, separable = list(treatment = "a")), "exactly two values")
  expect_error(sim_surv(n = 20, causes = list(e, e), covariates = list(a = sim_binary(0.5), m = sim_binary(0.5, ~ a, 1)), seed = 1,
                        separable = list(treatment = "a")), "depend on the treatment")
})

# ---- covariates that change over follow-up (discrete time) -----------------------------------------------------------------------------------------

tvc_causes <- list(y = list(scale = "discrete", breaks = 0:4, intercept = -2, formula = ~ a + h, coef = c(-0.5, 0.6)),
                   d = list(scale = "discrete", intercept = -2.5, formula = ~ a + h, coef = c(0.4, 0.7)))
tvc_h <- function(b = -1.2, component = "D") list(h = list(type = "binary", intercept = -1.5, formula = ~ h_lag + a, coef = c(2, b), component = component, initial = list(intercept = -1)))
tvc_exact <- function(ay, ad, b = -1.2, a_cov = ad) {
  P <- c(1 - stats::plogis(-1), stats::plogis(-1))
  p1 <- stats::plogis(-1.5 + 2 * 0:1 + b * a_cov); Tm <- cbind(1 - p1, p1)
  hy <- stats::plogis(-2 - 0.5 * ay + 0.6 * 0:1); hd <- stats::plogis(-2.5 + 0.4 * ad + 0.7 * 0:1)
  F1 <- 0; out <- numeric(4)
  for (k in 1:4) {
    if (k > 1) P <- as.vector(P %*% Tm)
    F1 <- F1 + sum(P * (1 - hd) * hy); out[k] <- F1
    P <- P * (1 - hd) * (1 - hy)
  }
  out
}
tvc_sim <- function(n = 200, ..., tv = tvc_h(), seed = 5) sim_surv(n = n, causes = tvc_causes, covariates = list(a = sim_binary(0.5)), time_covariates = tv, seed = seed, rng = "core", truth_paths = 20000, ...)

test_that("time-varying covariates: layout of the data and reproducibility", {
  d <- tvc_sim(censoring = cens_exponential(0.1))
  x <- as.data.frame(d)
  expect_identical(names(x), c("id", "start", "stop", "status", "a", "h"))
  expect_identical(sort(unique(x$id)), 1:200)
  expect_true(all(x$stop > x$start))
  expect_true(all(x$start[!duplicated(x$id)] == 0))
  same <- x$id[-1L] == x$id[-nrow(x)]
  expect_true(all(x$start[-1L][same] == x$stop[-nrow(x)][same]))
  expect_true(all(x$status[duplicated(x$id, fromLast = TRUE)] == 0L))
  expect_equal(as.data.frame(tvc_sim(50, censoring = cens_exponential(0.1))), x[x$id <= 50, ], ignore_attr = TRUE)
  expect_output(print(d), "Time-varying covariates: h")
  expect_output(print(d), "200 subjects")
  expect_output(summary(d), "Monte Carlo")
  r <- sim_surv(n = 30, causes = tvc_causes, covariates = list(a = sim_binary(0.5)), time_covariates = tvc_h(), seed = 3, truth = FALSE)
  expect_equal(as.data.frame(sim_surv(n = 30, causes = tvc_causes, covariates = list(a = sim_binary(0.5)), time_covariates = tvc_h(), seed = 3, truth = FALSE)), as.data.frame(r))
})

test_that("time-varying covariates: truth and separable truth against the exact g-formula", {
  d <- tvc_sim(separable = list(treatment = "a"), truth_at = data.frame(a = 1))
  expect_equal(d@truth$cif[1L, -1L, 1L], tvc_exact(1, 1), tolerance = 0.01, ignore_attr = TRUE)
  sp <- d@truth$separable
  expect_identical(sp$estimators, "ipw_y")
  for (ay in 0:1) for (ad in 0:1) expect_equal(sp$risk$risk[sp$risk$a_y == ay & sp$risk$a_d == ad & sp$risk$time > 0], tvc_exact(ay, ad), tolerance = 0.01)
  # the same covariate attached to the other component follows a_Y
  y <- tvc_sim(tv = tvc_h(component = "Y"), separable = list(treatment = "a"))@truth$separable
  expect_identical(y$estimators, "ipw_d")
  expect_equal(y$risk$risk[y$risk$a_y == 1 & y$risk$a_d == 0 & y$risk$time > 0], tvc_exact(1, 0, a_cov = 1), tolerance = 0.01)
  expect_identical(tvc_sim(tv = tvc_h(b = 0), separable = list(treatment = "a"))@truth$separable$estimators, c("ipw_d", "ipw_y"))
  both <- c(tvc_h(), list(g = list(type = "normal", intercept = 0, formula = ~ g_lag + a, coef = c(0.5, 1), sd = 1, component = "Y")))
  b <- tvc_sim(tv = both, separable = list(treatment = "a"))
  expect_length(b@truth$separable$estimators, 0L)
  expect_output(print(b), "none \\(both components")
})

test_that("time-varying covariates: the data, discrete censoring and the estimators of the package", {
  d <- tvc_sim(20000, separable = list(treatment = "a"), censoring = list(scale = "discrete", intercept = -3, formula = ~ h, coef = 0.8))
  x <- as.data.frame(d)
  g <- stats::glm(h ~ a, stats::binomial(), x[x$start == 0, ])
  expect_equal(unname(stats::coef(g)[2L]), 0, tolerance = 0.1)
  expect_true(any(x$stop %% 1 == 0.5 & x$status == 0L))
  f <- separable_effects(Event(stop, status, entry = start) ~ h, x, "a", id = "id", breaks = 0:4, method = "ipw_y", randomized = TRUE, censoring = ~ h, B = 0, times = 4)
  e <- f@estimates[f@estimates$time == 4, ]
  for (i in seq_len(nrow(e))) expect_equal(e$risk[i], tvc_exact(e$a_y[i], e$a_d[i])[4L], tolerance = 0.07)
  expect_error(cox(Event(stop, status == 1, entry = start) ~ a + h, x), NA)
  expect_error(csc(Event(stop, status, entry = start) ~ a + h, x), NA)
  # without time-varying covariates, discrete censoring keeps one row per subject
  w <- sim_surv(n = 2000, causes = tvc_causes[1:2], covariates = list(a = sim_binary(0.5), h = sim_binary(0.3)),
                censoring = list(scale = "discrete", intercept = -2), separable = list(treatment = "a"), seed = 2, rng = "core")
  expect_identical(names(as.data.frame(w)), c("time", "status", "a", "h"))
  # proportion censored in discrete time: censoring is the first event of an interval, so P = sum_k S(k - 1) plogis(-2), averaged over a and h
  pc <- stats::plogis(-2)
  want <- mean(sapply(seq_len(nrow(w@data)), function(i) {
    ev <- (1 - stats::plogis(-2.5 + 0.4 * w@data$a[i] + 0.7 * w@data$h[i])) * (1 - stats::plogis(-2 - 0.5 * w@data$a[i] + 0.6 * w@data$h[i]))
    sum(((1 - pc) * ev)^(0:3)) * pc
  }))
  expect_equal(mean(w@data$status == 0L & w@data$time < 4), want, tolerance = 0.1)
  expect_null(w@truth$mcse)
})

test_that("time-varying covariates: messages", {
  bad <- function(tv = tvc_h(), causes = tvc_causes, ..., msg) expect_error(sim_surv(n = 20, causes = causes, covariates = list(a = sim_binary(0.5)), time_covariates = tv, seed = 1, truth_paths = 1000, ...), msg)
  bad(causes = list(list(baseline = "exponential", rate = 1), list(baseline = "exponential", rate = 1)), msg = "needs 'measure_times'")
  bad(list(list(type = "binary", intercept = 0)), msg = "named list")
  bad(list(a = list(type = "binary", intercept = 0)), msg = "are taken")
  bad(list(h = list(type = "count", intercept = 0)), msg = "'type'")
  bad(list(h = list(type = "normal", intercept = 0)), msg = "'sd'")
  bad(list(h = list(type = "binary", intercept = 0, sd = 1)), msg = "'sd' belongs")
  bad(list(h = list(type = "binary", intercept = 0, formula = ~ h, coef = 1)), msg = "not drawn yet")
  bad(list(h = list(type = "binary", intercept = 0, rate = 1)), msg = "unknown element")
  bad(tvc_h(component = NULL), separable = list(treatment = "a"), msg = "component")
  bad(list(h = list(type = "binary", intercept = 0, initial = list(intercept = 0, formula = ~ a, coef = 1))), separable = list(treatment = "a"), msg = "precedes the treatment")
  bad(c(tvc_h(component = "Y"), list(g = list(type = "binary", intercept = 0, formula = ~ h + a, coef = c(1, 1), component = "D"))), separable = list(treatment = "a"), msg = "draws the covariates of component")
  bad(target = list(censored = 0.2), msg = "'target'")
  bad(truth_paths = 10, msg = "truth_paths")
  bad(censoring = list(scale = "discrete", intercept = 0), censoring_strata = ~ a, msg = "'censoring_strata'")
  bad(entry = cens_uniform(0, 1), msg = "'entry' is not offered")
})

test_that("numerical inversion of a cumulative hazard with a steep tail returns the event time (rtsafe step rule)", {
  # the third cause forces inversion; before the rule, about one time in eight was far too large here
  cz <- list(list(baseline = "weibull", rate = 0.15, shape = 1.2, formula = ~ x, coef = 0.3), list(baseline = "gompertz", rate = 0.03, shape = 0.1),
             list(baseline = "pwexp", cuts = 1, rates = c(1e-10, 1e-10)))
  t <- as.data.frame(sim_surv(causes = cz, data = data.frame(x = rep(-4, 20000)), seed = 1, rng = "core", truth = FALSE))$time
  H <- 0.15 * exp(-1.2) * t^1.2 + 0.3 * expm1(0.1 * t) + 1e-10 * t
  expect_lt(max(H), 40)
  expect_gt(stats::ks.test(-expm1(-H), "punif")$p.value, 1e-3)
})

test_that("truth_at takes more than 50 rows, with the values of single calls; the default stays limited", {
  d <- data.frame(x = seq(-1, 1, length.out = 120))
  cz <- list(list(baseline = "weibull", rate = 0.2, shape = 1.4, formula = ~ x, coef = 0.6), list(baseline = "weibull", rate = 0.1, shape = 0.9, formula = ~ x, coef = -0.4))
  s <- function(at, ...) sim_surv(data = d, causes = cz, times = c(1, 3), tau = 5, seed = 1, rng = "core", truth_at = at, ...)@truth
  a <- s(d); b <- s(d[c(1, 77, 120), , drop = FALSE])
  expect_identical(dim(a$cif)[1L], 120L)
  expect_equal(a$cif[c(1, 77, 120), , ], b$cif[, , ], tolerance = 1e-12, ignore_attr = TRUE); expect_equal(a$rmst[c(1, 77, 120)], b$rmst, tolerance = 1e-12, ignore_attr = TRUE)
  expect_error(s(NULL), "'truth_at' is needed: the data have 120")
  dc <- list(scale = "discrete", intercept = c(-2, -2), formula = ~ x, coef = 0.5)
  z <- tryCatch(sim_surv(data = d, causes = list(dc, dc), seed = 1, rng = "core", truth_at = d), error = conditionMessage)
  if (is.character(z)) expect_false(grepl("is needed: the data have", z)) else expect_identical(dim(z@truth$cif)[1L], 120L)
})
